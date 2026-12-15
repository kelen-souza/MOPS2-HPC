from pycompss.api.api import compss_wait_on, compss_barrier
from pycompss.api.task import task
from pycompss.api.parameter import COLLECTION_IN, IN
import apps
import argparse
import os
from pathlib import Path
import logging
from datetime import datetime

logger = logging.getLogger(__name__)
logger.setLevel(logging.INFO)

@task(sequence_files=IN, sequence_dir=IN, returns=dict)
def get_sequence_lengths(sequence_files, sequence_dir):
    sequence_lengths = {}
    for seq in sequence_files:
        seq_path = os.path.join(sequence_dir, seq)
        sequence_lengths[seq] = apps.get_seq_length(seq_path)
    return sequence_lengths

@task(raw_metrics=COLLECTION_IN, pair_ids=IN, split_files=IN, similar=IN, returns=dict)
def process_pairwise_metrics(raw_metrics, pair_ids, split_files, similar):
    identities = []
    for m in raw_metrics:
        identities.append(apps.compute_identity(m))
    pairs = []
    for (seq1, seq2), identity in zip(pair_ids, identities):
        pairs.append((seq1, seq2, identity))
    similarity = {s: {} for s in split_files}
    for s1, s2, identity in pairs:
        similarity[s1][s2] = identity
        similarity[s2][s1] = identity
    if not similar:
        distance = {
            s: {t: 100.0 - similarity[s][t] for t in similarity[s]} for s in similarity
        }
        metric_name = "average pairwise distance (100 - identity)"
    else:
        distance = similarity
        metric_name = "average pairwise identity"
    avg_metric = {}
    for s in split_files:
        if distance[s]:
            avg_metric[s] = sum(distance[s].values()) / len(distance[s])
        else:
            avg_metric[s] = 0.0
    first_selected = max(avg_metric, key=avg_metric.get)
    return {
        "pairs": pairs,
        "distance": distance,
        "avg_metric": avg_metric,
        "first_selected": first_selected,
        "metric_name": metric_name
    }

def main(input_alignment_file, base_work_dir, max_sequences, pastar_threads, similar, bench_file):
    align_out = "alignment.00.txt"
    logger.info("Creating sequences directories...")
    sequence_dir = os.path.join(base_work_dir, "sequences")
    os.makedirs(sequence_dir, exist_ok=True)
    logger.info("Splitting the sequences...")
    split_files = compss_wait_on(apps.split_sequences(input_alignment_file, sequence_dir))
    logger.info("Creating pairs directories...")
    pairs_rootdir = os.path.join(base_work_dir, "pair_sequences")
    os.makedirs(pairs_rootdir, exist_ok=True)
    pair_ids = []
    logger.info("Creating the pairs files...")
    for i in range(len(split_files)):
        for j in range(i + 1, len(split_files)):
            pair_id = (split_files[i].split(".")[-2] + "_" + split_files[j].split(".")[-2])
            pair_dir = os.path.join(pairs_rootdir, pair_id)
            os.makedirs(pair_dir, exist_ok=True)
            pair_ids.append((split_files[i], split_files[j]))
    raw_metrics = []
    logger.info("Loading benchmark file...")
    data = apps.load_benchmark(bench_file)
    logger.info("Training regression model and getting sequence lengths...")
    coef = apps.train_model(data)
    sequence_lengths = get_sequence_lengths(split_files, sequence_dir)
    coef = compss_wait_on(coef)
    sequence_lengths = compss_wait_on(sequence_lengths)
    logger.info("Running MASA on the pairs...")
    logger.info("Choosing the best number of threads for each pair...")
    for seq1, seq2 in pair_ids:
        pair_id = seq1.split(".")[-2] + "_" + seq2.split(".")[-2]
        pair_dir = os.path.join(pairs_rootdir, pair_id)
        seq1f = os.path.join(sequence_dir, seq1)
        seq2f = os.path.join(sequence_dir, seq2)
        l_seq1 = sequence_lengths[seq1]
        l_seq2 = sequence_lengths[seq2]
        complexity = l_seq1 * l_seq2
        best_thread = apps.choose_threads(complexity, coef)
        alignf = Path(os.path.join(pair_dir, align_out))
        logger.info(
            f"Pair {seq1} x {seq2}: "
            f"lengths=({l_seq1}, {l_seq2}), "
            f"complexity={complexity}, "
            f"selected_threads={best_thread}"
        )
        apps.masa(pair_dir, seq1f, seq2f, alignf, best_thread)
        metrics = apps.get_metrics(pair_dir, alignf, seq1, seq2)
        raw_metrics.append(metrics)
    logger.info("Processing pairwise metrics...")
    processed_metrics = compss_wait_on(
        process_pairwise_metrics(raw_metrics, pair_ids, split_files, similar)
    )
    pairs = processed_metrics["pairs"]
    distance = processed_metrics["distance"]
    avg_metric = processed_metrics["avg_metric"]
    first_selected = processed_metrics["first_selected"]
    metric_name = processed_metrics["metric_name"]
    logger.info(f"First sequence selected: {first_selected}")
    logger.info(f"Similar: {similar}")
    logger.info(f"Metric used: {metric_name}")
    logger.info(f"Average metric value: {avg_metric[first_selected]:.6f}")
    buffer = "Pairwise values:\n"
    for other in distance[first_selected]:
        buffer += (
            f"\t\t{first_selected} vs {other}: "
            + f"{distance[first_selected][other]:.6f}\n"
        )
    logger.info(buffer)
    logger.info("Writing pairwise sequences CSV...")
    csv_out = os.path.join(base_work_dir, "pairwise_identity.csv")
    apps.write_pairwise_csv(pairs, csv_out)
    logger.info("Selecting the sequences...")
    selected = apps.maxmin_selection(pairs, split_files, max_sequences, similar)
    joined_sequences = os.path.join(base_work_dir, "selected_sequences.fasta")
    logger.info("Writing the selected sequences into a file...")
    apps.write_selected_sequences(selected, sequence_dir, joined_sequences)
    msa_alignment = os.path.join(base_work_dir, "msa_alignment.fasta")
    logger.info("Running MASA...")
    compss_wait_on(apps.pastar(msa_alignment, pastar_threads, joined_sequences))
    compss_barrier()
    logger.info("Finished the execution!")

if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("-i", "--input", type=str, required=True, help="Multifasta file used as input")
    parser.add_argument(
        "-w",
        "--workdir",
        type=str,
        required=False,
        default=os.getcwd(),
        help="Working directory, where all the outputs will be stored",
    )

    parser.add_argument(
        "-m",
        "--max_seqs",
        type=int,
        required=False,
        default=5,
        help="Maximum number of sequences that will undergo the multi-sequence alignment with pastar",
    )

    parser.add_argument(
        "-p",
        "--pastar_threads",
        type=int,
        required=False,
        default=1,
        help="Number of threads to be used in pastar",
    )

    parser.add_argument(
        "--benchmark",
        type=str,
        required=True,
        help="Benchmark csv"
    )

    parser.add_argument(
        "--mode",
        choices=["divergent", "similar"],
        default="divergent"
    )

    args = parser.parse_args()
    similar = False
    if args.mode == "similar":
        similar = True
    timestamp = datetime.now().strftime("%Y%m%d_%H%M%S")
    log_filename = f"wf_run_{timestamp}.log"
    formatter = logging.Formatter(
        "%(asctime)s [%(levelname)s] %(name)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S"
    )
    file_handler = logging.FileHandler(log_filename)
    file_handler.setLevel(logging.INFO)
    file_handler.setFormatter(formatter)
    logger.addHandler(file_handler)
    console_handler = logging.StreamHandler()
    console_handler.setLevel(logging.INFO)
    console_handler.setFormatter(formatter)
    logger.addHandler(console_handler)

    main(args.input, args.workdir, args.max_seqs, args.pastar_threads, similar, args.benchmark)
