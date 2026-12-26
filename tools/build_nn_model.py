"""
Build the ONNX model for the `nn-classification` module.

Defines the IGLOO encoder and dense classifier and loads the trained weights
from `nn_classifier.h5`.
"""

import sys
from pathlib import Path

import h5py
import numpy as np
import onnx
from onnx import TensorProto, helper, numpy_helper

WEIGHTS_FILE = Path(__file__).parent / "nn_classifier.h5"
MODEL_FILE = Path(__file__).parents[1] / "genomad" / "data" / "nn_classifier.onnx"

N_TOKENS = 5_997  # 4-mers in a 6,000 bp window
VOCABULARY_SIZE = 257  # 256 4-mers, plus 0 for words with ambiguous bases
N_CHANNELS = 128
KERNEL_SIZE = 6
POOL_SIZE = 8
BATCH_NORM_EPSILON = 1e-3
OPSET = 17
IR_VERSION = 8


class GraphBuilder:
    """
    Collects the nodes and constants of an ONNX graph.
    """

    def __init__(self) -> None:
        self.nodes = []
        self.initializers = []

    def constant(self, array) -> str:
        name = f"constant_{len(self.initializers)}"
        array = np.ascontiguousarray(array)
        self.initializers.append(numpy_helper.from_array(array, name))
        return name

    def add(self, op_type: str, *inputs: str, output: str | None = None, **attributes):
        output = output or f"{op_type}_{len(self.nodes)}"
        self.nodes.append(
            helper.make_node(op_type, list(inputs), [output], **attributes)
        )
        return output


def read_weights(path: Path) -> dict[str, np.ndarray]:
    weights = {}

    def visit(name, item):
        if isinstance(item, h5py.Dataset):
            weights[name.removesuffix(":0")] = item[()]

    with h5py.File(path) as fin:
        fin.visititems(visit)
    return weights


def embedding_conv(g: GraphBuilder, tokens: str, kernel, bias) -> str:
    """
    Causal convolution over one-hot tokens as a sum of table lookups.
    """
    # Extra zero row for left padding
    padding_token = g.constant(np.array(VOCABULARY_SIZE, dtype=np.int32))
    total = None
    for i in range(KERNEL_SIZE):
        table = g.constant(
            np.vstack([kernel[i], np.zeros((1, N_CHANNELS), np.float32)])
        )
        shift = KERNEL_SIZE - 1 - i
        shifted = tokens
        if shift:
            pads = g.constant(np.array([0, shift, 0, -shift]))
            shifted = g.add("Pad", tokens, pads, padding_token)
        lookup = g.add("Gather", table, shifted, axis=0)
        total = lookup if total is None else g.add("Add", total, lookup)
    total = g.add("Add", total, g.constant(bias))
    return g.add("Transpose", total, perm=[0, 2, 1])


def conv(g: GraphBuilder, x: str, kernel, bias) -> str:
    """
    Causal convolution. Keras kernels are (width, in, out), ONNX's (out, in, width).
    """
    return g.add(
        "Conv",
        x,
        g.constant(kernel.transpose(2, 1, 0)),
        g.constant(bias),
        kernel_shape=[KERNEL_SIZE],
        pads=[KERNEL_SIZE - 1, 0],
    )


def check_uniform_attention(weights: dict[str, np.ndarray], name: str) -> None:
    """
    Check that the IGLOO patch weights are zero so they can be left out of the
    ONNX graph.
    """
    for key in ("w_mult", "w_summer", "w_bias", "w_qk"):
        if np.abs(weights[f"model/{name}/{key}"]).max() > 1e-20:
            sys.exit(f"{name}/{key} is not zero, so the patches can't be left out.")


def igloo(g: GraphBuilder, x: str, weights: dict[str, np.ndarray], name: str) -> str:
    """
    Uniform-weight IGLOO attention, which averages the projected and pooled
    feature map. Takes `(batch, channels, positions)`.
    """
    check_uniform_attention(weights, name)
    x = g.add("Transpose", x, perm=[0, 2, 1])
    x = g.add("MatMul", x, g.constant(weights[f"model/{name}/w_v"][0]))
    x = g.add("Transpose", x, perm=[0, 2, 1])
    x = g.add("MaxPool", x, kernel_shape=[POOL_SIZE], strides=[POOL_SIZE])
    # Average in two steps of 7 x 107. Adding sequentially in float32 shifts scores by up to 6e-5.
    x = g.add("Reshape", x, g.constant(np.array([-1, N_CHANNELS, 7, 107])))
    x = g.add("ReduceMean", x, axes=[3], keepdims=0)
    return g.add("ReduceMean", x, axes=[2], keepdims=0)


def dense(g: GraphBuilder, x: str, weights, name: str, **kwargs) -> str:
    kernel = g.constant(weights[f"{name}/kernel"])
    return g.add("Gemm", x, kernel, g.constant(weights[f"{name}/bias"]), **kwargs)


def batch_norm_relu(g: GraphBuilder, x: str, weights, name: str) -> str:
    """
    At inference time, batch normalization is a fixed scale and offset.
    """
    gamma, beta, mean, variance = (
        weights[f"{name}/{key}"].astype(np.float64)
        for key in ("gamma", "beta", "moving_mean", "moving_variance")
    )
    scale = gamma / np.sqrt(variance + BATCH_NORM_EPSILON)
    offset = beta - mean * scale
    x = g.add("Mul", x, g.constant(scale.astype(np.float32)))
    x = g.add("Add", x, g.constant(offset.astype(np.float32)))
    return g.add("Relu", x)


def build_model(weights: dict[str, np.ndarray]) -> onnx.ModelProto:
    def kernel_and_bias(name):
        return weights[f"model/{name}/kernel"], weights[f"model/{name}/bias"]

    g = GraphBuilder()
    # Encoder
    x = embedding_conv(g, "tokens", *kernel_and_bias("conv1d"))
    x = g.add("LeakyRelu", x, alpha=0.1)
    first_branch = igloo(g, x, weights, "igloo1d_kernel")
    for name in ("conv1d_1", "conv1d_2"):
        x = g.add("LeakyRelu", conv(g, x, *kernel_and_bias(name)), alpha=0.1)
    second_branch = igloo(g, x, weights, "igloo1d_kernel_1")
    x = g.add("Concat", first_branch, second_branch, axis=1)
    x = dense(g, x, weights, "model/dense")
    x = batch_norm_relu(g, x, weights, "model/batch_normalization")
    # Classifier
    x = dense(g, x, weights, "dense_1/dense_1")
    x = batch_norm_relu(g, x, weights, "batch_normalization_1/batch_normalization_1")
    x = dense(g, x, weights, "dense_2/dense_2")
    g.add("Softmax", x, output="scores", axis=-1)

    graph = helper.make_graph(
        g.nodes,
        "genomad_nn_classifier",
        [helper.make_tensor_value_info("tokens", TensorProto.INT32, ["n", N_TOKENS])],
        [helper.make_tensor_value_info("scores", TensorProto.FLOAT, ["n", 3])],
        g.initializers,
    )
    model = helper.make_model(
        graph,
        opset_imports=[helper.make_opsetid("", OPSET)],
        ir_version=IR_VERSION,
        producer_name="genomad",
    )
    onnx.checker.check_model(model, full_check=True)
    return model


def main() -> None:
    onnx.save(build_model(read_weights(WEIGHTS_FILE)), MODEL_FILE)
    print(f"Model written to {MODEL_FILE}.")


if __name__ == "__main__":
    main()
