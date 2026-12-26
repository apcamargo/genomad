import sys
from collections import deque
from collections.abc import Iterator
from concurrent.futures import ThreadPoolExecutor
from contextlib import closing
from itertools import groupby, islice
from pathlib import Path

import numpy as np
from rich.console import Console
from rich.progress import (
    BarColumn,
    Progress,
    TextColumn,
    TimeRemainingColumn,
)

from genomad import sequence, utils
from genomad._paths import GenomadData, GenomadOutputs


def read_windows(
    fasta_path: Path, single_window: bool
) -> Iterator[tuple[str, sequence.Sequence]]:
    """
    Yield `(seq_name, window)` pairs for classification.
    """
    max_windows = 1 if single_window else None
    for seq in sequence.read_fasta(fasta_path, strip_n=True):
        for window_n, seq_window in enumerate(
            sequence.seq_windows(seq, 6_000, 2_500, max_windows=max_windows)
        ):
            if window_n > 0 and seq_window.count("N") > 4_000:
                continue
            yield seq.accession, seq_window


class Classifier:
    """
    Classify sequences with the neural network using `threads` threads. Up to
    four windows run at once.
    """

    def __init__(self, threads: int) -> None:
        # Lazy import to avoid slowing down other modules
        import onnxruntime as ort

        # More than four workers use a lot more memory. Give extra threads to each window instead.
        self.n_workers = min(4, threads)
        options = ort.SessionOptions()
        options.intra_op_num_threads = threads - self.n_workers + 1
        options.inter_op_num_threads = 1
        # Disable the arena so workers don't keep peak memory allocated
        options.enable_cpu_mem_arena = False
        self.session = ort.InferenceSession(
            GenomadData.nn_model_file, options, providers=["CPUExecutionProvider"]
        )

    def _classify_window(self, seq_window: sequence.Sequence) -> np.ndarray:
        padded_window = seq_window.seq_ascii.ljust(6_000, b"N")
        tokens = sequence.tokenize_dna(padded_window, 4)[np.newaxis]
        return self.session.run(["scores"], {"tokens": tokens})[0][0]

    def _classify_windows(
        self, fasta_path: Path, single_window: bool
    ) -> Iterator[tuple[str, np.ndarray]]:
        """
        Yield window scores in order. Sequences are read as needed, so the
        whole input is never in memory.
        """
        windows = read_windows(fasta_path, single_window)
        jobs = deque()
        executor = ThreadPoolExecutor(self.n_workers)
        try:
            while True:
                # Keep jobs queued so workers stay busy
                for name, window in islice(windows, 3 * self.n_workers - len(jobs)):
                    jobs.append((name, executor.submit(self._classify_window, window)))
                if not jobs:
                    break
                name, job = jobs.popleft()
                yield name, job.result()
        finally:
            # Cancel queued jobs on error or interrupt
            executor.shutdown(cancel_futures=True)

    def classify(
        self,
        fasta_path: Path,
        single_window: bool,
        description: str,
        console: Console,
    ) -> tuple[np.ndarray, np.ndarray]:
        """
        Return sequence names and their mean window scores.
        """
        names, predictions = [], []
        with Progress(
            TextColumn("{task.description}", justify="right"),
            BarColumn(bar_width=None),
            "[progress.percentage]{task.percentage:>3.1f}%",
            "|",
            TimeRemainingColumn(elapsed_when_finished=True),
            console=console,
            transient=True,
        ) as progress:
            task = progress.add_task(description, total=None)
            n_windows = sum(1 for _ in read_windows(fasta_path, single_window))
            progress.update(task, total=n_windows)
            # Cancel queued jobs if the loop fails
            with closing(
                self._classify_windows(fasta_path, single_window)
            ) as window_scores:
                for name, group in groupby(window_scores, key=lambda x: x[0]):
                    total, count = np.zeros(3), 0
                    for _, scores in group:
                        total += scores
                        count += 1
                        progress.update(task, advance=1)
                    names.append(name)
                    predictions.append((total / count).astype(np.float32))
        return np.array(names), np.array(predictions)


def main(
    input_path,
    output_path,
    single_window,
    restart,
    threads,
    verbose,
):
    # Create `output_path` if it does not exist
    if not output_path.is_dir():
        output_path.mkdir()
    # Define the prefix and the output files
    prefix = input_path.stem
    if utils.is_compressed(input_path) != utils.Compression.uncompressed:
        prefix = prefix.rsplit(".", 1)[0]
    outputs = GenomadOutputs(prefix, output_path)
    # Create the console
    console = utils.HybridConsole(
        output_file=outputs.nn_classification_log, verbose=verbose
    )
    # Create a dictionary containing the parameters
    parameter_dict = {
        "single_window": single_window,
    }
    # Check if the find-provirus module was executed
    classify_proviruses = utils.check_provirus_execution(
        prefix, input_path, output_path
    )

    # Display the module header
    output_files_path_list = [
        outputs.nn_classification_execution_info,
        outputs.nn_classification_output,
        outputs.nn_classification_npz_output,
    ]
    output_files_description_list = [
        "execution parameters",
        "contig classification: tabular format",
        "contig classification: binary format",
    ]
    if classify_proviruses:
        output_files_path_list.extend(
            [
                outputs.provirus_nn_classification_output,
                outputs.provirus_nn_classification_npz_output,
            ]
        )
        output_files_description_list.extend(
            [
                "provirus classification: tabular format",
                "provirus classification: binary format",
            ]
        )
    utils.display_header(
        console,
        "nn-classification",
        (
            "This will classify the input sequences into chromosome, plasmid, "
            "or virus based on the nucleotide sequence."
        ),
        outputs.nn_classification_dir,
        output_files_path_list,
        output_files_description_list,
    )

    # Check the input FASTA file
    is_valid_fasta, _ = sequence.check_fasta(input_path)
    if not is_valid_fasta:
        console.error(
            f"[u]{input_path}[/u] is either empty or contains multiple entries "
            "with the same identifier. Please check your input FASTA file and "
            "execute [cyan]genomad nn-classification[/cyan] again."
        )
        sys.exit(1)

    # Print initial log
    console.log("Executing [cyan]genomad nn-classification[/cyan].")

    # Check if steps can be skipped
    skip = False
    if (
        outputs.nn_classification_execution_info.exists()
        and any(path.exists() for path in output_files_path_list)
        and not restart
    ):
        # Check if the previous execution used the same input file and parameters
        if utils.compare_executions(
            input_path, parameter_dict, outputs.nn_classification_execution_info
        ):
            skip = True
            console.log(
                "Previous execution detected. Steps will be skipped "
                "unless their outputs are not found. Use the [cyan]"
                "--restart[/cyan] option to force the execution of all "
                "the steps again."
            )
        else:
            console.log(
                "The input file or the parameters changed since the last "
                "execution. Previous outputs will be overwritten."
            )

    # If necessary, create the subdirectory
    if not outputs.nn_classification_dir.is_dir():
        console.log(
            f"Creating the [green]{outputs.nn_classification_dir}[/green] directory."
        )
        outputs.nn_classification_dir.mkdir()

    # Delete the results of previous executions
    if not skip:
        utils.delete_files(
            [
                outputs.nn_classification_output,
                outputs.nn_classification_npz_output,
                outputs.provirus_nn_classification_output,
                outputs.provirus_nn_classification_npz_output,
            ]
        )

    # Write the execution data to `execution_info_output`
    utils.write_execution_info(
        "nn_classification",
        input_path,
        parameter_dict,
        outputs.nn_classification_execution_info,
    )

    # Load the model only if needed
    classifier = None

    # Classify sequences and write `nn_classification_npz_output`
    if skip and outputs.nn_classification_npz_output.exists():
        console.log(
            f"[green]{outputs.nn_classification_npz_output.name}[/green] was found. Skipping "
            "sequence classification."
        )
        contig_names = np.load(outputs.nn_classification_npz_output)["contig_names"]
        contig_predictions = np.load(outputs.nn_classification_npz_output)[
            "predictions"
        ]
    else:
        classifier = Classifier(threads)
        contig_names, contig_predictions = classifier.classify(
            input_path,
            single_window,
            "Classifying sequences",
            console.regular_console,
        )
        if not len(contig_names):
            console.error("No sequences were found. Please check your input FASTA.")
            sys.exit(1)
        console.log("Sequences classified.")
        with console.status(
            "Writing sequence classification in binary format to [green]"
            f"{outputs.nn_classification_npz_output.name}[/green]."
        ):
            np.savez_compressed(
                outputs.nn_classification_npz_output,
                contig_names=contig_names,
                predictions=contig_predictions,
            )
            console.log(
                "Sequence classification in binary format written to [green]"
                f"{outputs.nn_classification_npz_output.name}[/green]."
            )

    # Write `nn_classification_output`
    with console.status(
        "Writing sequence classification in tabular format to [green]"
        f"{outputs.nn_classification_output.name}[/green]."
    ):
        utils.write_score_output(
            outputs.nn_classification_output, contig_names, contig_predictions
        )
        console.log(
            "Sequence classification in tabular format written to [green]"
            f"{outputs.nn_classification_output.name}[/green]."
        )

    # Classify proviruses and write `provirus_nn_classification_npz_output`
    if (
        skip
        and classify_proviruses
        and outputs.provirus_nn_classification_npz_output.exists()
    ):
        console.log(
            f"[green]{outputs.provirus_nn_classification_npz_output.name}[/green] was found. "
            "Skipping provirus classification."
        )
        provirus_names = np.load(outputs.provirus_nn_classification_npz_output)[
            "provirus_names"
        ]
        provirus_predictions = np.load(outputs.provirus_nn_classification_npz_output)[
            "predictions"
        ]
    elif classify_proviruses:
        classifier = classifier or Classifier(threads)
        provirus_names, provirus_predictions = classifier.classify(
            outputs.find_proviruses_nucleotide_output,
            single_window,
            "Classifying proviruses",
            console.regular_console,
        )
        console.log("Proviruses classified.")
        with console.status(
            "Writing provirus classification in binary format to [green]"
            f"{outputs.provirus_nn_classification_npz_output.name}[/green]."
        ):
            np.savez_compressed(
                outputs.provirus_nn_classification_npz_output,
                provirus_names=provirus_names,
                predictions=provirus_predictions,
            )
            console.log(
                "Provirus classification in binary format written to [green]"
                f"{outputs.provirus_nn_classification_npz_output.name}[/green]."
            )

    # Write `provirus_nn_classification_output`
    if classify_proviruses:
        with console.status(
            "Writing provirus classification in tabular format to [green]"
            f"{outputs.provirus_nn_classification_output.name}[/green]."
        ):
            utils.write_score_output(
                outputs.provirus_nn_classification_output,
                provirus_names,
                provirus_predictions,
            )
            console.log(
                "Provirus classification in tabular format written to [green]"
                f"{outputs.provirus_nn_classification_output.name}[/green]."
            )

    console.log("geNomad nn-classification finished!", style="yellow")
