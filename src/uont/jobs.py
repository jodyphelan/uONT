"""Jobs that implement individual steps of the uONT processing workflow.

The higher-level process functions select and compose these jobs into workflows.
Most jobs are also exposed as individual CLI commands.
"""

from collections import OrderedDict, defaultdict
import csv
import datetime
from glob import glob
import json
import os
import logging
import random
import tempfile
import shutil
import gzip
import pysam
import time
import numpy as np
from tqdm import tqdm
import platform
import subprocess as sp
from typing import Optional, Tuple
from .utils import get_filetype, run_cmd, run_in_tempdir, timeit, g, return_job_status, JobStatus, get_software_version
from .types import FullPath, QCMetrics
from .qc import Fasta
from joblib import Parallel, delayed
import pysam




@return_job_status
@timeit
def job_fastq_filter_chopper(
    input_fastq: FullPath,
    output_fastq: FullPath,
    threads: int = 4,
    quality: int = 10,
    minreadlen: int = 1000,
) -> None:
    """Filter reads by quality and minimum length with chopper.
    
    Args:
        input_fastq (FullPath): Path to input fastq file.
        output_fastq (FullPath): Path to output filtered fastq file.
        threads (int): Number of threads to use. Defaults to 4.
        quality (int): Minimum quality threshold. Defaults to 10.
        minreadlen (int): Minimum read length in base pairs. Defaults to 1000.

    Returns:
        JobStatus: ``SUCCESS`` when filtering completes; ``FAILED`` if it raises an
            exception.
    """
    g[f'tool_version:chopper'] = get_software_version('chopper')
    logging.info(f"Running chopper on {input_fastq} with output {output_fastq} using {threads} threads.")
    cmd = f"chopper -t {threads} -q {quality} -l {minreadlen} -i {input_fastq} | pigz -p {threads} -c > {output_fastq}"
    run_cmd(cmd)

# src/uont/jobs.py

@timeit
@run_in_tempdir
def job_assemble_miniasm(
    input_fastq: FullPath, 
    output_assembly: FullPath, 
    threads: int,
    **kwargs
) -> None:
    """Assemble reads with miniasm after all-versus-all minimap2 mapping.

    Args:
        input_fastq (FullPath): Path to the input FASTQ file.
        output_assembly (FullPath): Path where the assembly FASTA will be written.
        threads (int): Number of threads to use for minimap2.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    logging.info(f"Running miniasm with input: {input_fastq}")

    # First we run minimap2 to generate the overlaps (not shown here), then we run miniasm on the overlaps.
    cmd = f"minimap2 -x ava-ont -t {threads} {input_fastq} {input_fastq} | pigz -p {threads} -c > overlaps.paf.gz"
    run_cmd(cmd)

    # Construct and log the miniasm command here
    cmd = f"miniasm -f {input_fastq} overlaps.paf.gz > miniasm_assembly.gfa"
    # Execute the command (e.g., via subprocess)
    run_cmd(cmd)

    # The output of miniasm is a GFA file. We need to convert it to FASTA format. 
    for line in open("miniasm_assembly.gfa"):
        if line.startswith("S"):
            parts = line.strip().split("\t")
            contig_name = parts[1]
            contig_seq = parts[2]
            with open("miniasm_assembly.fasta", "a") as fasta_out:
                fasta_out.write(f">{contig_name}\n{contig_seq}\n")
     
    # Copy the output assembly to the final destination if needed (e.g., if miniasm writes to a temp file)
    shutil.copy("miniasm_assembly.fasta", output_assembly)

@return_job_status
@timeit
@run_in_tempdir
def job_ont_pre_assembly_qc(
    input_fastq: FullPath,
    output_fastq: FullPath,
    threads: int = 4,
    quality: int = 12,
    minreadlen: int = 1000,
    headcrop: int = 80,
    tailcrop: int = 80,
    keeppercent: int = 90,
    **kwargs
) -> JobStatus:
    """Crop and filter nanopore reads with chopper and filtlong.

    Chopper removes fixed numbers of bases from both read ends and applies the
    quality and length thresholds. Filtlong then retains the highest-quality
    reads up to ``keeppercent`` of the input bases.
    
    Args:
        input_fastq (FullPath): Path to input fastq file.
        output_fastq (FullPath): Path to output filtered fastq file.
        threads (int): Number of threads to use. Defaults to 4.
        quality (int): Minimum quality threshold. Defaults to 12.
        minreadlen (int): Minimum read length in base pairs. Defaults to 1000.
        headcrop (int): Number of bases to crop from the start of each read. Defaults to 80.
        tailcrop (int): Number of bases to crop from the end of each read. Defaults to 80.
        keeppercent (int): Percentage of reads to keep based on quality. Defaults to 90.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        JobStatus: ``SUCCESS`` when filtering completes; ``FAILED`` if it raises an
            exception.
    """
    for tool in ["chopper", "filtlong"]:
        g[f'tool_version:{tool}'] = get_software_version(tool)
    logging.info(f"Running basic filtering on {input_fastq} with output {output_fastq} using {threads} threads.")
    # chopper
    cmd = f"gunzip -c {input_fastq} | chopper --trim-approach fixed-crop --minlength {minreadlen} --quality {quality} --headcrop {headcrop} --tailcrop {tailcrop} -t {threads} > intermediate.fastq"
    run_cmd(cmd)
    # filtlong
    cmd = f"filtlong --min_length {minreadlen} --keep_percent {keeppercent} intermediate.fastq | pigz -p {threads} -c > {output_fastq}"
    run_cmd(cmd)
    return JobStatus.SUCCESS

@timeit
def job_remove_adapters_porechop(
    input_fastq: FullPath,
    output_fastq: FullPath,
    threads: int = 4,
) -> None:
    """Remove sequencing adapters using porechop_abi.
    
    Args:
        input_fastq (FullPath): Path to input fastq file.
        output_fastq (FullPath): Path to output adapter-trimmed fastq file.
        threads (int): Number of threads to use. Defaults to 4.

    Returns:
        None
    """
    g[f'tool_version:porechop_abi'] = get_software_version('porechop_abi')
    logging.info(f"Running porechop on {input_fastq} with output {output_fastq} using {threads} threads.")
    cmd = f"porechop_abi -t {threads} -i {input_fastq} -o {output_fastq}"
    run_cmd(cmd)

@timeit
@run_in_tempdir
def job_assemble_flye(
    input_fastq: FullPath,
    output_fasta: FullPath,
    threads: int = 4,
    **kwargs
) -> None:
    """Assemble reads into contigs using flye.
    
    Args:
        input_fastq (FullPath): Path to input fastq file with reads.
        output_fasta (FullPath): Path to output assembly fasta file.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): May include ``genome_size``, which is passed to
            Flye as ``--genome-size``. Other keys are ignored.

    Returns:
        None
    """
    
    logging.info(f"Running flye assembly on {input_fastq} using {threads} threads.")
        
    genome_size_string = f"--genome-size {kwargs['genome_size']}" if 'genome_size' in kwargs else ""
    cmd = f"flye --nano-raw {input_fastq} --out-dir assembly --threads {threads} {genome_size_string}"
    run_cmd(cmd)
    
    # move final assembly to output location
    shutil.move(f"assembly/assembly.fasta", output_fasta)

@return_job_status
@run_in_tempdir
def job_reorient_contigs_dnaapler(
    input_fasta: FullPath,
    output_fasta: FullPath,
    output_stats: FullPath,
    threads: int = 4,
    **kwargs
) -> JobStatus:
    """Reorient contigs with ``dnaapler all``.
    
    Args:
        input_fasta (FullPath): Path to input assembly fasta file.
        output_fasta (FullPath): Path where reoriented assembly fasta will be written.
        output_stats (FullPath): Destination for the dnaapler reorientation summary.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        JobStatus: ``SUCCESS`` when reorientation completes; ``FAILED`` if it raises
            an exception. The summary is moved only when ``output_stats`` is truthy.
    """
    g[f'tool_version:dnaapler'] = get_software_version('dnaapler')
    logging.info(f"Running dnaapler to reorient contigs in {input_fasta} using {threads} threads.")
    cmd = f"dnaapler all --input {input_fasta} --output output.dnaapler --threads {threads}"
    run_cmd(cmd)
    shutil.move("output.dnaapler/dnaapler_reoriented.fasta", output_fasta)
    logging.debug(f"Output stat is set to {output_stats}")
    if output_stats:
        shutil.move("output.dnaapler/dnaapler_all_reorientation_summary.tsv", output_stats)
    return JobStatus.SUCCESS

@timeit
@run_in_tempdir
def job_assemble_raven(
    input_fastq: FullPath,
    output_fasta: FullPath,
    threads: int = 4,
    **kwargs
) -> None:
    """Assemble reads into contigs using raven.
    
    Args:
        input_fastq (FullPath): Path to input fastq file with reads.
        output_fasta (FullPath): Path to output assembly fasta file.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    
    logging.info(f"Running raven assembly on {input_fastq} using {threads} threads.")
    
    cmd = f"raven --threads {threads} {input_fastq} > raven_assembly.fasta"
    run_cmd(cmd)

    # mkdir called autocycler_assemblies
    if not os.path.exists("autocycler_assemblies"):
        os.makedirs("autocycler_assemblies")
    
    # move final assembly to output location
    shutil.move("raven_assembly.fasta", output_fasta)



def job_reheader_fasta(
    input_fasta: FullPath,
    run_report: FullPath,
    output_fasta: FullPath,
    sample_name: str,
) -> None:
    """
    Reheader a FASTA file using information from the run report JSON file.

    Headers for contigs recorded in the run report use the format
    ``>{sample_name}_c{contig_name}_{length}bp_{circular_or_linear}
    circular={circular}``. Headers for contigs missing from the report are retained.

    Args:
        input_fasta (FullPath): Path to the input FASTA file.
        run_report (FullPath): Path to the run report JSON file.
        output_fasta (FullPath): Path where the reheadered FASTA will be written.
        sample_name (str): Sample name to include in the header.
    
    Returns:
        None
    """
    contig_info = {row['contig']: row for row in json.load(open(run_report))['contig_info']}


    with open(output_fasta, "w") as fasta_out:
        for l in open(input_fasta):
            if l.startswith(">"):
                contig_name = l.strip().split()[0][1:]  # Remove '>' and get contig name
                if contig_name in contig_info:
                    info = contig_info[contig_name]
                    circular_or_linear = 'c' if info.get('circular', False) else 'l'
                    new_header = f">{sample_name}_c{contig_name}_{info['length']}bp_{circular_or_linear} circular={info.get('circular', False)}\n"
                    fasta_out.write(new_header)
                else:
                    logging.warning(f"Contig {contig_name} not found in run report. Keeping original header.")
                    fasta_out.write(l)
            else:
                fasta_out.write(l)

    
@return_job_status    
@run_in_tempdir
def job_get_contig_depths(
    input_fasta: FullPath,
    input_fastq: FullPath,
    output_depths: FullPath,
    threads: int = 4,
    **kwargs
) -> JobStatus:
    """Calculate mean and median depth for each assembly contig.

    Reads are mapped with minimap2, including zero-coverage positions in the
    calculation. The output is a JSON list with ``contig``, ``mean_depth``,
    ``median_depth``, and ``length`` fields.
    
    Args:
        input_fasta (FullPath): Path to input assembly fasta file.
        input_fastq (FullPath): Path to input fastq reads file.
        output_depths (FullPath): Path where contig depth information will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        JobStatus: ``SUCCESS`` when depth calculation completes; ``FAILED`` if it
            raises an exception.
    """
    logging.info(f"Calculating contig depths for {input_fasta} using reads from {input_fastq} with {threads} threads.")

    for tool in ["minimap2", "samtools"]:
        g[f'tool_version:{tool}'] = get_software_version(tool)
    
    # Map reads to assembly
    cmd = f"minimap2 -ax map-ont -t {threads} {input_fasta} {input_fastq} | samtools sort -@ {threads} -o mapped.bam -"
    run_cmd(cmd)
    
    # Index the BAM file
    cmd = f"samtools index mapped.bam"
    run_cmd(cmd)
    
    fasta = pysam.FastaFile(input_fasta)
    depths = {}
    for seq in fasta.references:
        contig_length = fasta.get_reference_length(seq)
        depths[seq] = [0 for _ in range(contig_length)]
    # Calculate depth
    cmd = f"samtools depth -a mapped.bam > depth.txt"
    run_cmd(cmd)

    for l in open("depth.txt"):
        row = l.strip().split("\t")
        contig = row[0]
        pos = int(row[1]) - 1  # Convert to 0-based index
        depth = int(row[2])
        depths[contig][pos] = depth

    results = []
    for contig, depth_list in depths.items():

        mean = np.mean(depth_list)
        median = np.median(depth_list)
        results.append({
            "contig": contig,
            "mean_depth": round(mean, 2),
            "median_depth": round(median, 2),
            "length": len(depth_list)
        })
    
    json.dump(results, open(output_depths, "w"), indent=4)
    return JobStatus.SUCCESS

def bam2fastq(
    input_bam: FullPath,
    output_fastq: FullPath,
    threads: int = 4,
) -> None:
    """Convert BAM file to FASTQ format using samtools.
    
    Args:
        input_bam (FullPath): Path to input BAM file.
        output_fastq (FullPath): Path where output FASTQ file will be written.
        threads (int): Number of threads to use. Defaults to 4.

    Returns:
        None
    """
    g[f'tool_version:samtools'] = get_software_version('samtools')
    logging.info(f"Converting BAM {input_bam} to FASTQ {output_fastq} using {threads} threads.")
    cmd = f"samtools fastq -@ {threads} {input_bam} | pigz -p {threads} -c > {output_fastq}"
    run_cmd(cmd)

@return_job_status
@timeit
@run_in_tempdir
def job_assemble_autocycler(
    input_fastq: FullPath,
    output_fasta: FullPath,
    genome_size: int,
    output_temp_asm_dir: FullPath,
    threads: int = 4,
    threads_per_assembly: int = 1,
    parallel_assembly_jobs: int = 4,
    assembly_timeout_seconds: Optional[float] = None,
    assemblers: Tuple[str] = ("flye", "miniasm","nextdenovo", "raven","plassembler","myloasm","metamdbg"),
    min_read_depth: int = 10,
    max_contigs: int = 80,
    max_samples: int = 4,
    additional_assemblies_dir: Optional[FullPath] = None,
    **kwargs
) -> None:
    """Run the full Autocycler multi-assembler workflow.

    The workflow subsamples reads, runs each selected Autocycler helper assembler,
    compresses and clusters the assemblies, then trims, resolves, and combines
    QC-passing clusters into a consensus assembly.
    
    Workflow:
        1. Subsample reads into multiple subsets
        2. Run QC on subsampled reads with seqkit
        3. Assemble each subset using every selected assembler
        4. Compress assemblies
        5. Cluster assemblies
        6. Trim and resolve clusters
        7. Combine clusters into single consensus assembly
    
    Args:
        input_fastq (FullPath): Path to input fastq file with reads.
        output_fasta (FullPath): Destination path for the consensus FASTA file.
        genome_size (int): Estimated genome size in base pairs.
        output_temp_asm_dir (FullPath): Destination directory for intermediate
            per-assembler FASTA files. Files are moved only when this value is truthy.
        threads (int): Number of threads to use. Defaults to 4.
        threads_per_assembly (int): Threads assigned to each helper assembler.
            Defaults to 1.
        parallel_assembly_jobs (int): Number of helper assemblies to run in
            parallel. Defaults to 4.
        assembly_timeout_seconds (Optional[float]): Timeout for one helper assembly,
            in seconds. ``None`` disables the timeout.
        assemblers (Tuple[str, ...]): Autocycler helper assemblers to run. Defaults
            to ``("flye", "miniasm", "nextdenovo", "raven", "plassembler",
            "myloasm")``; ``nextdenovo`` is skipped on ARM64.
        min_read_depth (int): Minimum read depth for subsampling. Defaults to 10.
        max_contigs (int): Maximum number of contigs accepted by Autocycler.
            Defaults to 80.
        max_samples (int): Maximum number of subsampled read sets to generate. Defaults to 4.
        additional_assemblies_dir (Optional[FullPath]): Directory of assembly files to
            copy into the Autocycler assembly set before compression.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        JobStatus: ``SUCCESS`` when the function returns normally; ``FAILED`` if it
            raises an exception. If no clusters pass QC, the function returns without
            writing ``output_fasta`` and is still reported as ``SUCCESS``.
    """
    logging.info(f"Starting autocycler assembly workflow")
    
    if platform.machine() == "arm64":
        assemblers = tuple(a.lower() for a in assemblers if a != "nextdenovo")
        logging.warning("NextDenovo is not currently supported on ARM64 architecture. It will be skipped in the autocycler workflow.")
    else:
        assemblers = tuple(a.lower() for a in assemblers)

    g[f'tool_version:autocycler'] = get_software_version('autocycler')
    for assembler in assemblers:
        g[f'tool_version:{assembler}'] = get_software_version(assembler)
    g['assemblers_used'] = assemblers
    
    # Create output directory structure
    autocycler_output_dir = 'autocycler'
    if not os.path.exists(autocycler_output_dir):
        os.makedirs(autocycler_output_dir)
    
    # 1. Subsample reads
    logging.info(f"Subsampling reads into subsets with minimum read depth {min_read_depth}X")
    subsample_cmd = f"autocycler subsample --reads {input_fastq} --out_dir {autocycler_output_dir}/subsampled_reads --genome_size {genome_size} --min_read_depth {min_read_depth} --count {max_samples}"
    run_cmd(subsample_cmd)
    
    # 2. QC on subsampled reads
    logging.info("Running QC on subsampled reads")
    qc_cmd = f"seqkit stats -Ta {autocycler_output_dir}/subsampled_reads/sample_0*.fastq > {autocycler_output_dir}/subsamples_QC.tsv"
    run_cmd(qc_cmd)
    
    # 3. Make assemblies for each subsampled read
    logging.info(f"Creating assemblies using {assemblers}")
    os.makedirs(f"{autocycler_output_dir}/autocycler_assemblies", exist_ok=True)

    if additional_assemblies_dir:
        logging.info(f"Copying additional assemblies from {additional_assemblies_dir} to {autocycler_output_dir}/autocycler_assemblies")
        for assembly_file in glob(f"{additional_assemblies_dir}/*"):
            shutil.copy(assembly_file, f"{autocycler_output_dir}/autocycler_assemblies/")
    
    # Get list of sample files

    sample_files = sorted(glob(f"{autocycler_output_dir}/subsampled_reads/sample_*.fastq"))

    combinations = [(sample_file, assembler) for sample_file in sample_files for assembler in assemblers]

    def assemble_sample(sample_file, assembler, threads_per_job=threads_per_assembly):
        """Run one Autocycler helper assembler for a subsampled read set."""
        sample_num = os.path.basename(sample_file).replace("sample_", "").replace(".fastq", "")
        logging.debug(f"Assembling sample {sample_num} with {assembler}")
        # monitor execution times
        start_time = time.time()
        assembly_cmd = f"autocycler helper {assembler} --reads {sample_file} --out_prefix {autocycler_output_dir}/autocycler_assemblies/{assembler}_{sample_num} --threads {threads_per_job} --genome_size {genome_size}"
        try:
            run_cmd(assembly_cmd, timeout=assembly_timeout_seconds)
        except TimeoutError as exc:
            logging.warning(
                f"Assembly timed out for sample {sample_num} with {assembler} after {assembly_timeout_seconds} seconds"
            )
        end_time = time.time()
        elapsed_time = end_time - start_time
        logging.info(f"Execution time for subset assembly {sample_num} with {assembler}: {elapsed_time:.2f} seconds")

    # Use joblib to parallelize the assembly of samples
    logging.info(
        f"Running assemblies in parallel with {parallel_assembly_jobs} jobs in parallel, each with {threads_per_assembly} threads"
        + (f" and a per-job timeout of {assembly_timeout_seconds} seconds" if assembly_timeout_seconds else "")
    )
    Parallel(n_jobs=parallel_assembly_jobs, backend="threading")(delayed(assemble_sample)(sample_file, assembler) for sample_file, assembler in combinations)

    # 3.5 remove any empty assembly files
    logging.info("Removing empty assembly files")
    assembly_files = glob(f"{autocycler_output_dir}/autocycler_assemblies/*_*.fasta")
    for assembly_file in assembly_files:
        if os.path.getsize(assembly_file) == 0:
            logging.warning(f"Removing empty assembly file: {assembly_file}")
            os.remove(assembly_file)
            
    # 4. Compress assemblies
    logging.info("Compressing assemblies")
    compress_cmd = f"autocycler compress -i {autocycler_output_dir}/autocycler_assemblies -a {autocycler_output_dir}/autocycler_out --threads {threads} --max_contigs {max_contigs}"
    run_cmd(compress_cmd)
    
    # 5. Cluster assemblies
    logging.info("Clustering assemblies")
    cluster_cmd = f"autocycler cluster -a {autocycler_output_dir}/autocycler_out --max_contigs {max_contigs}"
    run_cmd(cluster_cmd)
    
    # 6. Trim and resolve clusters
    logging.info("Trimming and resolving clusters")

    ## check for qc_pass clusters
    if not glob(f"{autocycler_output_dir}/autocycler_out/clustering/qc_pass/cluster_*"):
        logging.warning("No clusters passed QC. Check the clustering output and adjust parameters if necessary.")
        return None
    
    cluster_dirs = glob(f"{autocycler_output_dir}/autocycler_out/clustering/qc_pass/cluster_*")
    for cluster_dir in tqdm(sorted(cluster_dirs),desc="Processing clusters"):
        logging.debug(f"Processing {os.path.basename(cluster_dir)}")
        trim_cmd = f"autocycler trim -c {cluster_dir} --threads {threads}"
        run_cmd(trim_cmd)
        resolve_cmd = f"autocycler resolve -c {cluster_dir}"
        run_cmd(resolve_cmd)
    
    # 7. Combine clusters into single assembly
    logging.info("Combining clusters into single assembly")
    combine_cmd = f"autocycler combine -a {autocycler_output_dir}/autocycler_out -i {autocycler_output_dir}/autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa"
    run_cmd(combine_cmd)


    # Move final assembly to output location
    shutil.move(f"{autocycler_output_dir}/autocycler_out/consensus_assembly.fasta", output_fasta)
    logging.info(f"Autocycler assembly workflow completed. Final assembly written to {output_fasta}")

    if output_temp_asm_dir:
        shutil.move(f"{autocycler_output_dir}/autocycler_assemblies", output_temp_asm_dir)
        logging.info(f"Temporary assembly files moved to {output_temp_asm_dir}")

@timeit
def job_estimate_genome_size_lrge(
    input_fastq: FullPath,
    threads: int = 4,
):
    """Estimate genome size using lrge.

    Invokes the lrge command-line tool and returns the size it writes to a
    temporary output file.

    Args:
        input_fastq (FullPath): Path to input fastq file.
        threads (int): Number of threads to use. Defaults to 4.

    Returns:
        int: Estimated genome size in base pairs.
    """
    g[f'tool_version:lrge'] = get_software_version('lrge')
    logging.info(f"Running lrge genome size estimation on {input_fastq} using {threads} threads.")
    with tempfile.NamedTemporaryFile(delete=False) as tmp:
        cmd = f"lrge {input_fastq} -t {threads} -o {tmp.name}"
        run_cmd(cmd)
        genome_size = tmp.read().decode().strip()
        logging.info(f"Estimated genome size: {genome_size}")
    return int(genome_size)

@timeit
def job_estimate_genome_size_autocycler(
    input_fastq: FullPath,
    threads: int = 4,
) -> int:
    """Estimate genome size using autocycler.
    
    Uses autocycler's helper genome_size command to estimate the genome size
    from the input reads.
    
    Args:
        input_fastq (FullPath): Path to input fastq file.
        threads (int): Number of threads to use. Defaults to 4.
    
    Returns:
        int: Estimated genome size in base pairs.
    """
    g[f'tool_version:autocycler'] = get_software_version('autocycler')
    logging.info(f"Running autocycler genome size estimation on {input_fastq} using {threads} threads.")
    #autocycler helper genome_size --reads $isolate.trim.q"$q_out".1000.fastq --threads "$t"
    with tempfile.NamedTemporaryFile(delete=False) as tmp:
        cmd = f"autocycler helper genome_size --reads {input_fastq} --threads {threads} > {tmp.name}"
        run_cmd(cmd)
        genome_size = tmp.read().decode().strip()
        logging.info(f"Estimated genome size: {genome_size}")
    return int(genome_size)


@timeit
def job_downsample_filtlong(
    input_fastq: FullPath,
    output_fastq: FullPath,
    target_bases: int,
    threads: int = 4,
) -> None:
    """Downsample reads to a target number of bases using filtlong.
    
    Selects the highest quality reads to reach the target base count,
    using mean quality weighting.
    
    Args:
        input_fastq (FullPath): Path to input fastq file.
        output_fastq (FullPath): Path to output downsampled fastq file.
        target_bases (int): Target number of bases to retain.
        threads (int): Number of pigz compression threads to use. Defaults to 4.

    Returns:
        None
    """
    logging.info(f"Running filtlong downsample on {input_fastq} with target bases {target_bases} to output {output_fastq}.")
    g[f'tool_version:filtlong'] = get_software_version('filtlong')
    cmd = f"filtlong --target_bases {target_bases} --mean_q_weight 10 {input_fastq} | pigz -p {threads} -c > {output_fastq}"
    run_cmd(cmd)

def bam_get_num_reads(input_bam: FullPath) -> int:
    """Get the number of reads in a BAM file.

    Args:
        input_bam (FullPath): Path to input BAM file.

    Returns:
        int: Number of reads in the BAM file.
    """
    print(input_bam)
    # print size of the BAM file
    print(f"Size of BAM file {input_bam}: {os.path.getsize(input_bam)} bytes")
    # index the BAM file if it doesn't already have an index
    if not os.path.exists(input_bam + ".bai"):
        run_cmd(f"samtools index {input_bam}")
    bam = pysam.AlignmentFile(input_bam, "rb", check_sq=False)
    for i,rec in enumerate(bam):
        pass
    num_reads = i + 1
    bam.close()
    return num_reads

def fastq_get_num_reads(input_fastq: FullPath) -> int:
    """Get the number of reads in a FASTQ file.

    Args:
        input_fastq (FullPath): Path to input FASTQ file.

    Returns:
        int: Number of reads in the FASTQ file.
    """
    import gzip
    open_func = gzip.open if input_fastq.endswith(".gz") else open
    with open_func(input_fastq, "rt") as f:
        num_reads = sum(1 for _ in f) // 4
    return num_reads

@return_job_status
@timeit
@run_in_tempdir
def job_polish_dorado(
    input_bam: FullPath,
    input_assembly: FullPath,
    output_assembly: FullPath,
    threads: int = 4,
    models_path: str = None,
    rounds: int = 2,
    **kwargs
) -> JobStatus:
    """Polish an assembly with one or more Dorado rounds.

    Each round aligns ``input_bam`` to the current assembly and then runs
    ``dorado polish``. Original FASTA headers are restored in the final output.
    
    Args:
        input_bam (FullPath): Path to input BAM file used for polishing.
        input_assembly (FullPath): Path to input assembly fasta file to polish.
        output_assembly (FullPath): Path where polished assembly will be written.
        threads (int): Number of threads to use. Defaults to 4.
        models_path (str): Optional directory containing Dorado models.
        rounds (int): Number of alignment and polishing rounds. Defaults to 2.
        kwargs (dict[str, object]): Additional options. The ``run_in_tempdir``
            decorator supplies ``tmp_dir`` internally.

    Returns:
        JobStatus: ``SUCCESS`` when polishing completes; ``FAILED`` if it raises an
            exception.
    """
    logging.info(f"Running dorado polishing on {input_assembly}")
    g[f'tool_version:dorado'] = get_software_version('dorado')
    tmp_dir = kwargs.get("tmp_dir")
    os.makedirs(tmp_dir, exist_ok=True)

    header_info = {}
    for l in open(input_assembly):
        if l.startswith(">"):
            contig_name = l.strip().split()[0][1:]  # Remove '>' and get contig name
            header_info[contig_name] = l.strip()[1:]  # Store the full header without '>'

    if models_path:
        logging.info(f"Using custom dorado models from {models_path}")
        models_string = f"--models-directory {models_path}"
    else:
        models_string = ""

    for round in range(1, rounds+1):
        # align
        cmd = f"dorado aligner -t {threads} {input_assembly} {input_bam} | samtools sort -@ {threads} -o aligned_{round}.bam -"
        run_cmd(cmd)
        cmd = f"samtools index aligned_{round}.bam"
        run_cmd(cmd)

        tmp_asm = f"round{round}_asm.fasta"
        cmd = f"dorado polish -t {threads} --ignore-read-groups --bacteria aligned_{round}.bam {input_assembly} {models_string} > {tmp_asm}"
        run_cmd(cmd)
        input_assembly = tmp_asm  # Update input_assembly for the next round

    reheadered_asm = f"reheadered_asm.fasta"
    fasta = pysam.FastaFile(tmp_asm)
    with open(reheadered_asm, "w") as out:
        for contig in fasta.references:
            out.write(f">{header_info[contig]}\n")
            out.write(fasta.fetch(contig) + "\n")
    shutil.move(reheadered_asm, output_assembly)
    logging.info(f"Dorado polishing completed. Output: {output_assembly}")
    return JobStatus.SUCCESS



@return_job_status
@timeit
@run_in_tempdir
def job_polish_medaka(
    input_reads: FullPath,
    input_assembly: FullPath,
    output_assembly: FullPath,
    threads: int = 4,
    medaka_batch_size: int = 100,
    **kwargs
) -> JobStatus:
    """Polish an assembly twice with Medaka consensus.
    
    The function first attempts the bacterial model. If the first round reports
    that the input is incompatible with that model, both rounds use Medaka's
    default model instead.
    
    Args:
        input_reads (FullPath): Path to input fastq reads file used for polishing.
        input_assembly (FullPath): Path to input assembly fasta file to polish.
        output_assembly (FullPath): Path where final polished assembly will be written.
        threads (int): Number of threads to use. Defaults to 4.
        medaka_batch_size (int): Batch size passed to ``medaka_consensus``.
            Defaults to 100.
        kwargs (dict[str, object]): Additional options. The ``run_in_tempdir``
            decorator supplies ``tmp_dir`` internally.

    Returns:
        JobStatus: ``SUCCESS`` when polishing completes; ``FAILED`` if it raises an
            exception.
    """
    
    logging.info(f"Running medaka polishing (round 1) for {input_assembly}")
    g[f'tool_version:medaka'] = get_software_version('medaka')
    tmp_dir = kwargs.get("tmp_dir")
    tmp_dir1 = os.path.join(tmp_dir, "round1")
    os.makedirs(tmp_dir1, exist_ok=True)
    # Round 1: Polish original assembly
    cmd_round1 = f"OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 medaka_consensus -b {medaka_batch_size} -t {threads} -i {input_reads} -d {input_assembly} -o {tmp_dir1} --bacteria"
    # run command and check check stdout for "ERROR"
    result1 = sp.run(cmd_round1, shell=True, capture_output=True, text=True)
    bacteria_model_working = True
    if result1.returncode != 0:
        if "ERROR: --bacteria was specified but input data was not compatible." in result1.stdout:
            logging.warning("Medaka round 1 failed with --bacteria model. Retrying without --bacteria flag.")
            bacteria_model_working = False
            cmd_round1 = f"OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 medaka_consensus -f -b {medaka_batch_size} -t {threads} -i {input_reads} -d {input_assembly} -o {tmp_dir1}"
            run_cmd(cmd_round1)
        else:
            logging.error(f"Medaka round 1 failed with error:\n{result1.stdout}")
            raise ValueError("Medaka polishing failed in round 1.")

    tmp_dir2 = os.path.join(tmp_dir, "round2")
    os.makedirs(tmp_dir2, exist_ok=True)
    if bacteria_model_working:
        logging.info(f"Running medaka polishing (round 2) with bacteria model for {tmp_dir1}/consensus.fasta")
        cmd_round2 = f"OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 medaka_consensus -b {medaka_batch_size} -t {threads} -i {input_reads} -d {tmp_dir1}/consensus.fasta -o {tmp_dir2} --bacteria"
    else:
        cmd_round2 = f"OMP_NUM_THREADS=2 MKL_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2 medaka_consensus -f -b {medaka_batch_size} -t {threads} -i {input_reads} -d {tmp_dir1}/consensus.fasta -o {tmp_dir2}"
    run_cmd(cmd_round2)

    shutil.move(f"{tmp_dir2}/consensus.fasta", output_assembly)
    logging.info(f"Medaka polishing completed. Output: {output_assembly}")
    return JobStatus.SUCCESS


@run_in_tempdir
def job_map_reads_minimap2(
    input_reads: FullPath,
    input_assembly: FullPath,
    output_bam: FullPath,
    threads: int = 4,
    **kwargs
) -> None:
    """Map reads to an assembly using minimap2 and output sorted BAM.
    
    Args:
        input_reads (FullPath): Path to input fastq reads file.
        input_assembly (FullPath): Path to input assembly fasta file.
        output_bam (FullPath): Path where sorted BAM file will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options for interface symmetry.

    Returns:
        None
    """
    logging.info(f"Mapping reads to assembly with minimap2. Reads: {input_reads}, Assembly: {input_assembly}, Output BAM: {output_bam}")
    g[f'tool_version:minimap2'] = get_software_version('minimap2')
    g[f'tool_version:samtools'] = get_software_version('samtools')
    cmd = f"minimap2 -ax map-ont -t {threads} {input_assembly} {input_reads} | samtools sort -o {output_bam}"
    run_cmd(cmd)
    cmd = f"samtools index {output_bam}"
    run_cmd(cmd)

def job_mask_low_dp_regions(
    input_fasta: FullPath,
    bed_file: FullPath,
    output_fasta: FullPath
) -> None:
    """Mask BED intervals with ``N`` characters in the first FASTA contig.

    This function reads only the first reference sequence in ``input_fasta`` and
    writes only that sequence to ``output_fasta``. BED chromosome names are not
    validated.
    
    Args:
        input_fasta (FullPath): Path to input assembly fasta file.
        bed_file (FullPath): Path to BED file containing regions to mask.
        output_fasta (FullPath): Path where masked assembly fasta will be written.

    Returns:
        None
    """
    logging.info(f"Masking low depth regions in {input_fasta} using BED file {bed_file}. Output: {output_fasta}")
    refseq = pysam.FastaFile(input_fasta)
    seqname = refseq.references[0]
    sequence = list(refseq.fetch(seqname))
    
    for line in open(bed_file):
        row = line.strip().split("\t")
        start, end = int(row[1]), int(row[2])
        for i in range(start, end):
            sequence[i] = "N"
    
    with open(output_fasta, "w") as O:
        O.write(f">{seqname}\n{''.join(sequence)}\n")


@run_in_tempdir
def job_rmlst(
    input_fasta: FullPath,
    output_tsv: FullPath,
    **kwargs
) -> None:
    """Run rMLST analysis on an assembly to determine sequence type.
    
    Args:
        input_fasta (FullPath): Path to input assembly fasta file.
        output_tsv (FullPath): Path where rMLST results will be written.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    logging.info(f"Running rMLST analysis on {input_fasta}. Output: {output_tsv}")
    g[f'tool_version:rmlst'] = get_software_version('rmlst')
    cmd = f"rmlst -f {input_fasta} --species-only -o {output_tsv}"
    run_cmd(cmd)

@run_in_tempdir
def generate_low_dp_mask(
    bam: FullPath,
    ref: FullPath,
    outfile: FullPath,
    min_dp: int = 10,
    **kwargs
) -> None:
    """
    Generate one-base BED intervals for low-depth positions in the first reference.

    Positions not reported by ``samtools depth`` are treated as having zero depth.
    Args:
        bam (FullPath): Path to input BAM file with reads mapped to reference.
        ref (FullPath): Path to reference FASTA file.
        outfile (FullPath): Path where output BED file will be written.
        min_dp (int): Minimum read depth threshold for masking. Defaults to 10.
        kwargs (dict[str, object]): Additional options for interface symmetry.

    Returns:
        None
    """
    refseq = pysam.FastaFile(ref)
    seqname = refseq.references[0]
    dp = np.zeros(refseq.get_reference_length(seqname))
    tmp_depth_file = f"{outfile}.depth"
    cmd = f"samtools depth {bam} > {tmp_depth_file}"
    run_cmd(cmd)
    for l in open(tmp_depth_file):
        row = l.strip().split("\t")
        dp[int(row[1])-1] = int(row[2])

    masked_positions = []
    for i, d in enumerate(dp):
        if d < min_dp:
            masked_positions.append(i)

    with open(outfile,"w") as O:
        for i in masked_positions:
            O.write(f"{seqname}\t{i}\t{i+1}\n")

    shutil.move(outfile, f"{outfile}")

@timeit
@run_in_tempdir
def job_dehumanise_hostile(
        input_fastq: FullPath,
        output_fastq: FullPath,
        threads: int = 4,
        **kwargs
) -> None:
    """Remove human reads with hostile.
    
    Args:
        input_fastq (FullPath): Path to input fastq file with reads.
        output_fastq (FullPath): Path where dehumanised fastq will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    logging.info(f"Running hostile to dehumanise reads in {input_fastq}. Output: {output_fastq}")
    g[f'tool_version:hostile'] = get_software_version('hostile')
    gzip_output = output_fastq.endswith(".gz")
    if gzip_output:
        output_fastq = output_fastq[:-3]
    cmd = f"hostile clean --fastq1 {input_fastq} -t {threads} -o - > {output_fastq}"
    run_cmd(cmd)
    if gzip_output:
        cmd = f"pigz -p {threads} {output_fastq}"
        run_cmd(cmd)

@run_in_tempdir
def get_fastq_QC_metrics(
    input_fastq: FullPath,
    min_read_length: int = 1000,
    **kwargs
) -> QCMetrics:
    """Extract basic read metrics from ``seqkit stats`` output.

    Args:
        input_fastq (FullPath): Path to the FASTQ file to summarise.
        min_read_length (int): Accepted for API compatibility but not currently
            applied.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        dict[str, int]: Read N50, total read count, and total bases under the
            ``reads_n50``, ``reads_total_number``, and ``reads_total_bases`` keys.
    """
    g[f'tool_version:seqkit'] = get_software_version('seqkit')
    metrics = {}
    seqkit_stats_file = f"seqkit_stats.tsv"
    cmd = f"seqkit stats -Ta {input_fastq} > {seqkit_stats_file}"
    run_cmd(cmd)
    for row in csv.DictReader(open(seqkit_stats_file),delimiter="\t"):
        pass
    metrics["reads_n50"] = int(row["N50"])
    metrics["reads_total_number"] = int(row["num_seqs"])
    metrics["reads_total_bases"] = int(row["sum_len"])
    return metrics

@run_in_tempdir
def job_get_qc_metrics(
    input_reads: FullPath,
    input_fasta: FullPath,
    min_contig_length: int = 1000,
    **kwargs
) -> QCMetrics:
    """Calculate contig QC metrics for an assembly.

    ``input_reads`` is currently accepted for workflow compatibility but is not
    used. The function returns a dictionary containing only the ``contigs``
    metrics calculated by :class:`~uont.qc.Fasta`.

    Args:
        input_reads (FullPath): Path to input FASTQ reads. It is not currently
            used.
        input_fasta (FullPath): Path to input assembly fasta file with contigs.
        min_contig_length (int): Minimum contig length included in metrics.
            Defaults to 1000.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        dict[str, object]: Dictionary with a ``contigs`` entry.
    """
    fasta = Fasta(input_fasta)
    contig_metrics = fasta.qc_metrics(min_contig_length)

    metrics = {
        'contigs': contig_metrics
    }

    # metrics['genome_depth_estimate'] = metrics['reads']['reads_total_bases'] / metrics['contigs']['total_length']

    return metrics


def job_variant_calling_bcftools(
    reference_fasta: FullPath,
    input_bam: FullPath,
    output_vcf: FullPath,
    **kwargs
) -> None:
    """Generate a VCF file using bcftools.
    
    Args:
        reference_fasta (FullPath): Path to reference FASTA file.
        input_bam (FullPath): Path to input BAM file with reads mapped to reference.
        output_vcf (FullPath): Path where output VCF file will be written.
        kwargs (dict[str, object]): Additional options for interface symmetry.

    Returns:
        None
    """
    logging.info(f"Generating VCF with bcftools. BAM: {input_bam}, Reference: {reference_fasta}, Output VCF: {output_vcf}")
    g[f'tool_version:bcftools'] = get_software_version('bcftools')
    cmd = f"bcftools mpileup -a AD -f {reference_fasta} {input_bam} | bcftools call -mv -Oz -o {output_vcf}"
    run_cmd(cmd)
    cmd = f"bcftools index {output_vcf}"
    run_cmd(cmd)


def job_consensus_bcftools(
    reference_fasta: FullPath,
    input_fastq: FullPath,
    output_fasta: FullPath,
    **kwargs
) -> None:
    """Generate a consensus FASTA by mapping reads and calling variants.

    The function maps ``input_fastq`` to ``reference_fasta``, calls and indexes a
    VCF, annotates it with major alternative allele frequency (MAAF), retains
    variants with ``MAAF > 0.5``, and applies those variants with
    ``bcftools consensus``.
    
    Args:
        reference_fasta (FullPath): Path to reference FASTA file.
        input_fastq (FullPath): Path to reads used for mapping and variant calling.
        output_fasta (FullPath): Path where output consensus FASTA will be written.
        kwargs (dict[str, object]): May include ``threads`` for minimap2. Other
            keys are ignored.

    Returns:
        None
    """
    g[f'tool_version:bcftools'] = get_software_version('bcftools')
    bam_filename = f"{output_fasta}.bam"
    job_map_reads_minimap2(
        input_reads=input_fastq,
        input_assembly=reference_fasta,
        output_bam=bam_filename,
        threads=kwargs.get("threads", 4)
    )
    vcf_filename = f"{output_fasta}.vcf.gz"
    job_variant_calling_bcftools(
        reference_fasta=reference_fasta,
        input_bam=bam_filename,
        output_vcf=vcf_filename,
    )
    annotated_vcf_filename = f"{output_fasta}.annotated.vcf.gz"
    job_vcf_annotate_maaf(
        input_vcf=vcf_filename,
        output_vcf=annotated_vcf_filename
    )
    filtered_vcf_filename = f"{output_fasta}.filtered.vcf.gz"
    cmd = f"bcftools view -i 'INFO/MAAF>0.5' {annotated_vcf_filename} -Oz -o {filtered_vcf_filename}"
    run_cmd(cmd)
    cmd = f"bcftools index {filtered_vcf_filename}"
    run_cmd(cmd)
    logging.info(f"Generating consensus FASTA with bcftools. VCF: {filtered_vcf_filename}, Reference: {reference_fasta}, Output FASTA: {output_fasta}")
    cmd = f"bcftools consensus -f {reference_fasta} {filtered_vcf_filename} > {output_fasta}"
    run_cmd(cmd)

def job_consensus_medaka(
    input_reads: FullPath,
    input_assembly: FullPath,
    output_assembly: FullPath,
    threads: int = 4,
    **kwargs
):
    """Generate a consensus FASTA from an assembly and reads using medaka.
    
    Args:
        input_reads (FullPath): Path to input fastq reads file.
        input_assembly (FullPath): Path to input assembly fasta file to generate consensus from.
        output_assembly (FullPath): Path where consensus assembly will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options for interface symmetry.

    Returns:
        None
    """
    job_polish_medaka(
        input_reads=input_reads,
        input_assembly=input_assembly,
        output_assembly=output_assembly,
        threads=threads,
        **kwargs
    )

def job_vcf_annotate_maaf(
    input_vcf: str,
    output_vcf: str
):
    """Add a major alternative allele frequency (MAAF) INFO field to a VCF.

    For short variants, MAAF is the largest alternative allele depth divided by
    total allele depth. For structural variants, it is calculated from the
    ``DR``, ``DV``, ``RR``, and ``RV`` sample fields.

    Args:
        input_vcf (str): Path to the input VCF or compressed VCF.
        output_vcf (str): Path where the annotated VCF will be written.

    Returns:
        None
    """

    vcf_in = pysam.VariantFile(input_vcf, "r")
    header = vcf_in.header

    # add float INFO field
    tag = {'ID':'MAAF','Number':'1','Type':'Float','Description':'Major Alternative Allele Frequency'}
    header.add_meta('INFO',items=tag.items())


    vcf_out = pysam.VariantFile(output_vcf, "w", header=header)
    for var in vcf_in:
        # short variant
        if 'AD' in var.samples[0]:
            if var.samples[0]['AD'] == (None,):
                maaf = 0
            else:
            # calculate MAF from FMT/AD
                maaf = max(var.samples[0]['AD'][1:])/sum(var.samples[0]['AD'])

        elif 'SVTYPE' in var.info:
            # long variant
            # use DR:DV:RR:RV
            total_reads = var.samples[0]['DR'] + var.samples[0]['DV'] + var.samples[0]['RR'] + var.samples[0]['RV']
            if var.samples[0]['RR'] == (None,):
                maaf = 0
            elif total_reads==0:
                maaf = 0
            else:
                maaf = (var.samples[0]['DV'] + var.samples[0]['RV'])/total_reads
        else:
            # panic
            raise ValueError("No AD or SVTYPE in INFO field")
        var.info['MAAF'] = maaf
        vcf_out.write(var)

    vcf_in.close()
    vcf_out.close()

def job_mapping_stats_flagstat(
    input_bam: FullPath,
    output_json: FullPath
):
    """Generate mapping statistics in JSON format using samtools flagstat.
    
    Args:
        input_bam (FullPath): Path to input BAM file with reads mapped to reference.
        output_json (FullPath): Path where output JSON file with mapping stats will be written.
    Returns:
        None
    """
    logging.info(f"Generating mapping statistics with samtools flagstat. Input BAM: {input_bam}, Output JSON: {output_json}")
    g[f'tool_version:samtools'] = get_software_version('samtools')
    cmd = f"samtools flagstat {input_bam} -O json > {output_json}"
    run_cmd(cmd)

def extract_flagstat_stats(
    input_json: FullPath
) -> dict:
    """Extract relevant statistics from a samtools flagstat JSON output.
    
    Args:
        input_json (FullPath): Path to input JSON file generated by samtools flagstat.
    Returns:
        dict: Dictionary containing extracted statistics such as total reads, mapped reads, and percentage mapped.
    """
    with open(input_json) as f:
        data = json.load(f)
        total = data["QC-passed reads"]["total"]
        mapped = data["QC-passed reads"]["mapped"]
        percent_mapped = mapped/total*100 if total > 0 else 0
        return {
            'total': total,
            'mapped': mapped,
            '% mapped': percent_mapped
        }

def job_collate_flagstat_jsons(
    input_directories: list[FullPath],
    output_csv: FullPath
):
    """Collate ``flagstat.json`` summaries from multiple sample directories.

    One CSV row is written for each directory, using its basename as the sample
    identifier. Each directory must contain a ``flagstat.json`` file.

    Args:
        input_directories (list[FullPath]): Directories containing flagstat JSON
            files.
        output_csv (FullPath): Destination CSV path.

    Returns:
        None
    """

# extract the "QC-passed reads": ["total","mapped"]  from each json and average them across all jsons, then write to output_json
    results = []
    for dir in input_directories:
        json_path = os.path.join(dir, "flagstat.json")
        stats = extract_flagstat_stats(json_path)
        sample_name = os.path.basename(dir)
        results.append({
            'sample_id': sample_name,
            'total': stats['total'],
            'mapped': stats['mapped'],
            '% mapped': stats['% mapped']
        })

    with open(output_csv, "w") as O:
        O.write("sample_id,total,mapped,% mapped\n")
        for result in results:
            O.write(f"{result['sample_id']},{result['total']},{result['mapped']},{result['% mapped']:.2f}\n")

def job_collate_fasta_consensus(
    input_directories: list[FullPath],
    output_fasta: FullPath
):
    """Combine ``final_consensus.fasta`` files from sample directories.

    Each output header contains the source directory basename and the original
    reference name, separated by a space.

    Args:
        input_directories (list[FullPath]): Directories containing
            ``final_consensus.fasta`` files.
        output_fasta (FullPath): Destination combined FASTA path.

    Returns:
        None
    """
    with open(output_fasta, "w") as O:
        for dir in input_directories:
            fasta_path = os.path.join(dir, "final_consensus.fasta")
            sample_name = os.path.basename(dir)
            with pysam.FastaFile(fasta_path) as fasta:
                for record in fasta.references:
                    seq = fasta.fetch(record)
                    O.write(f">{sample_name} {record}\n{seq}\n")



def job_median_depth_samtools(
    input_bam: FullPath,
    output_json: FullPath
):
    """Calculate median depth across positions reported by ``samtools depth``.

    Zero-coverage positions are not included because the command does not use
    ``-a``. Depths from all references are pooled into one median.
    
    Args:
        input_bam (FullPath): Path to input BAM file with reads mapped to reference.
        output_json (FullPath): Path where output JSON file with median depth will be written.
    Returns:
        None
    """
    logging.info(f"Calculating median read depth with samtools depth. Input BAM: {input_bam}, Output JSON: {output_json}")
    g[f'tool_version:samtools'] = get_software_version('samtools')
    tmp_depth_file = f"{output_json}.depth"
    cmd = f"samtools depth {input_bam} > {tmp_depth_file}"
    run_cmd(cmd)
    depths = []
    for l in open(tmp_depth_file):
        row = l.strip().split("\t")
        depths.append(int(row[2]))
    median_depth = np.median(depths) if depths else 0
    with open(output_json, "w") as O:
        json.dump({"median_depth": median_depth}, O)


def job_read_length_histogram(
    input_fastq: FullPath,
    output_tsv: FullPath
):
    """Generate a read length histogram from a FASTQ file and save as TSV.
    
    Args:
        input_fastq (FullPath): Path to input FASTQ file with reads.
        output_tsv (FullPath): Path where output TSV file with read length histogram will be written. Columns: read_length, count.
    Returns:
        None
    """
    # bins of 50 bp up to 20 kb
    bins = list(range(0, 20001, 50))
    logging.info(f"Generating read length histogram from {input_fastq}. Output TSV: {output_tsv}")
    length_counts = {b: 0 for b in bins}
    with pysam.FastxFile(input_fastq) as fastq:
        for entry in fastq:
            length = len(entry.sequence)
            # find the nearest bin
            bin_length = min(bins, key=lambda x: abs(x - length))
            length_counts[bin_length] += 1

    with open(output_tsv, "w") as O:
        O.write("read_length\tcount\n")
        for length, count in sorted(length_counts.items()):
            length = str(length) if length < 20000 else "20000+"
            O.write(f"{length}\t{count}\n")


@run_in_tempdir
def job_map_reads_bwa(
    input_reads: FullPath,
    input_assembly: FullPath,
    output_bam: FullPath,
    threads: int = 4,
    **kwargs
) -> None:
    """Map reads to an assembly using bwa mem and output sorted BAM.
    
    Args:
        input_reads (FullPath): Path to input fastq reads file.
        input_assembly (FullPath): Path to input assembly fasta file.
        output_bam (FullPath): Path where sorted BAM file will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options for interface symmetry.

    Returns:
        None
    """
    g[f'tool_version:bwa'] = get_software_version('bwa')
    g[f'tool_version:samtools'] = get_software_version('samtools')
    logging.info(f"Mapping reads to assembly with bwa mem. Reads: {input_reads}, Assembly: {input_assembly}, Output BAM: {output_bam}")
    cmd = f"bwa index {input_assembly}"
    run_cmd(cmd)
    cmd = f"bwa mem -t {threads} {input_assembly} {input_reads} | samtools sort -o {output_bam}"
    run_cmd(cmd)
    cmd = f"samtools index {output_bam}"
    run_cmd(cmd)


@run_in_tempdir
def job_concatenate_ont_data(
    input_dir: FullPath,
    output_dir: FullPath,
    id_csv_file: FullPath,
    write_fastq: bool = False,
    threads: int = 4,
    remove_source_bams: bool = False,
    **kwargs
) -> None:
    """Combine barcode BAM files into one BAM per sample.

    The comma-delimited mapping file must contain ``barcode`` and ``sample_id``
    columns. BAM files are discovered below ``input_dir/<barcode>/``. Optionally,
    the function also writes gzipped FASTQ files and removes the source BAM files.

    Args:
        input_dir (FullPath): Path to input directory containing subdirectories for each barcode with BAM files.
        output_dir (FullPath): Path where concatenated BAM files will be written, one per sample.
        id_csv_file (FullPath): Path to the CSV mapping barcodes to sample IDs.
            Required columns: ``barcode``, ``sample_id``.
        write_fastq (bool): Write a gzipped FASTQ file for each combined BAM.
            Defaults to ``False``.
        threads (int): Number of pigz compression threads when ``write_fastq`` is
            enabled. Defaults to 4.
        remove_source_bams (bool): Remove barcode BAM files after they are copied or
            concatenated. Defaults to ``False``.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    logging.info(f"Concatenating ONT BAM files from {input_dir} into {output_dir} using ID CSV file {id_csv_file}")
    
    # Read ID CSV file
    barcode_to_sample = {}
    with open(id_csv_file, encoding="utf-8-sig") as f:
        reader = csv.DictReader(f)
        for row in reader:
            barcode = row["barcode"]
            sample_id = row["sample_id"]
            barcode_to_sample[barcode] = sample_id

    # Create output directory if it doesn't exist
    os.makedirs(output_dir, exist_ok=True)

    # Group BAM files by sample ID based on barcode
    sample_to_bams = defaultdict(list)
    for barcode, sample_id in barcode_to_sample.items():
        bam_files = glob(os.path.join(input_dir, barcode, "*.bam"))
        if not bam_files:
            logging.warning(f"BAM file not found for barcode {barcode} at expected path {os.path.join(input_dir, barcode, '*.bam')}")
        else:
            sample_to_bams[sample_id].extend(bam_files)

    # Concatenate BAM files for each sample
    for sample_id, bam_files in sample_to_bams.items():
        output_bam = os.path.join(output_dir, f"{sample_id}.bam")
        if len(bam_files) == 1:
            # If only one BAM file, just copy it
            shutil.copy(bam_files[0], output_bam)
            logging.info(f"Copied single BAM for sample {sample_id} to {output_bam}")
        else:
            with tempfile.NamedTemporaryFile() as tmp_bam_list:
                for bam in bam_files:
                    tmp_bam_list.write(f"{bam}\n".encode())
                tmp_bam_list.flush()
                cmd = f"samtools cat -f -b {tmp_bam_list.name} -o {output_bam}"
                run_cmd(cmd)
                logging.info(f"Concatenated BAM files for sample {sample_id} into {output_bam}")
        if remove_source_bams:
            for bam in bam_files:
                os.remove(bam)
                logging.debug(f"Removed source BAM file {bam} for sample {sample_id}")
        if write_fastq:
            output_fastq = os.path.join(output_dir, f"{sample_id}.fastq.gz")
            cmd = f"samtools fastq {output_bam} | pigz -p {threads} -c > {output_fastq}"
            run_cmd(cmd)
            logging.info(f"Wrote FASTQ for sample {sample_id} to {output_fastq}")

def job_bam_to_fastq(
        input_bam: str,
        output_fastq: str,
        threads: int = 4
):
    """Convert BAM file to FASTQ format.
    
    Args:
        input_bam (str): Path to input BAM file.
        output_fastq (str): Path where output FASTQ file will be written.
        threads (int): Number of threads to use. Defaults to 4.

    Returns:
        None
    """
    g[f'tool_version:samtools'] = get_software_version('samtools')
    cmd = f"samtools fastq {input_bam} | pigz -p {threads} -c > {output_fastq}"
    run_cmd(cmd)

def job_create_fake_asm(
    output_dir: FullPath,
    lab_id: str
):
    """Create a 100-kb, one-contig random FASTA fixture.

    Args:
        output_dir (FullPath): Path where the fake assembly FASTA file will be written.
        lab_id (str): Sample identifier used in the filename and contig header.

    Returns:
        None
    """
    os.makedirs(output_dir, exist_ok=True)
    output_fasta = os.path.join(output_dir, f"{lab_id}.contigs.fasta")
    with open(output_fasta, "w") as O:
        O.write(f">{lab_id}_contig1\n")
        O.write("".join(random.choices("ACGT", k=100000)) + "\n")
    logging.info(f"Created fake assembly FASTA at {output_fasta}")

def job_create_fake_fastq(
    output_fastq: FullPath,
):
    """Create an empty gzipped FASTQ fixture.

    Args:
        output_fastq (FullPath): Destination path for the empty gzip file.

    Returns:
        None
    """

    output_dir = os.path.dirname(output_fastq)
    os.makedirs(output_dir, exist_ok=True)
    fastq_file = os.path.join(output_dir, output_fastq)

    
    with gzip.open(fastq_file, "wb") as O:
        O.write(b"")

@run_in_tempdir
def job_remove_adapters_dorado(
    input_reads: FullPath,
    output_reads: FullPath,
    sequencing_kit: str,
    threads: int = 4,
    **kwargs
) -> None:
    """Trim sequencing adapters from BAM or gzipped FASTQ reads with Dorado.
    
    Args:
        input_reads (FullPath): Path to input BAM or gzipped FASTQ reads.
        output_reads (FullPath): Destination for adapter-trimmed reads. The output
            format follows the detected input format.
        sequencing_kit (str): Dorado sequencing-kit identifier used for trimming.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    g[f'tool_version:dorado'] = get_software_version('dorado')
    filetype = get_filetype(input_reads)
    if filetype == "bam":
        tempfile = 'trimmed.bam'
        cmd = f"dorado trim --sequencing-kit {sequencing_kit} --threads {threads} {input_reads} > {tempfile}"
    elif filetype == "fastq.gz":
        tempfile = 'trimmed.fastq.gz'
        cmd = f"dorado trim --sequencing-kit {sequencing_kit} --threads {threads} {input_reads} --emit-fastq | pigz -p {threads} -c > {tempfile}"

    run_cmd(cmd)

    shutil.move(tempfile, output_reads)

def extract_nanostats_metrics(
    input_nano_stats: FullPath
) -> dict:
    """Extract selected read-count, base-count, N50, quality, and Q-score metrics.
    
    Args:
        input_nano_stats (FullPath): Path to input TSV file generated by NanoStats.
    Returns:
        dict: Dictionary containing ``reads_total_number``, ``reads_total_bases``,
            ``reads_n50``, ``mean_quality``, and available ``above_Q*`` counts.
    """
    metrics = {}
    metrics_map = {
        'number_of_reads': 'reads_total_number',
        'number_of_bases': 'reads_total_bases',
        'n50': 'reads_n50',
        'mean_qual': 'mean_quality',
        'median_qual': 'median_quality',
        'Reads >Q10:': 'above_Q10',
        'Reads >Q15:': 'above_Q15',
        'Reads >Q20:': 'above_Q20',
        'Reads >Q25:': 'above_Q25',
        'Reads >Q30:': 'above_Q30',
    }
    for row in csv.DictReader(open(input_nano_stats), delimiter="\t"):
        if row['Metrics'] == 'number_of_reads':
            metrics['reads_total_number'] = int(float(row['dataset']))
        elif row['Metrics'] == 'number_of_bases':
            metrics['reads_total_bases'] = int(float(row['dataset']))
        elif row['Metrics'] == 'n50':
            metrics['reads_n50'] = float(row['dataset'].replace(',',''))
        elif row['Metrics'] == 'mean_qual':
            metrics['mean_quality'] = float(row['dataset'].replace(',',''))
        elif ">Q" in row['Metrics']:
            metrics[metrics_map[row['Metrics']]] = int(row['dataset'].split()[0])
                



    return metrics

def get_circular_contigs(
    input_contigs: FullPath,
) -> list:
    """Return names of FASTA records whose headers contain ``circular``.
    
    Args:
        input_contigs (FullPath): Path to input FASTA file with contigs.
    Returns:
        list: List containing circularised contig names.
    """
    circular_contigs = []
    for l in open(input_contigs):
        if l.startswith(">"):
            if "circular" in l.lower():
                circular_contigs.append(l[1:].split()[0])
    return circular_contigs
    
    
# def extract_dnaapler_metrics(
#     input_dnaapler: FullPath,
# ) -> list:
#     """Extract relevant metrics from a DNAapler TSV output.
    
#     Args:
#         input_dnaapler (FullPath): Path to input TSV file generated by DNAapler.
#         input_fasta (FullPath): Path to input FASTA file.
#     Returns:
#         list: List containing circularised contig names.
#     """
#     circular_contigs = []
#     for row in csv.DictReader(open(input_dnaapler), delimiter="\t"):
#         circular_contigs.append(row['Contig'].split()[0])

#     return circular_contigs



@run_in_tempdir
def job_write_report(
    output_report: FullPath,
    input_reads: Optional[FullPath] = None,
    input_fasta: Optional[FullPath] = None,
    nano_stats_file: Optional[FullPath] = None,
    dnaapler_file: Optional[FullPath] = None,
    depth_report_file: Optional[FullPath] = None,
    pipeline_checkpoints: Optional[dict] = None,
    **kwargs
):
    """Write a JSON report containing available workflow metrics and metadata.

    The report always includes the uONT version, input command, and timestamp.
    Optional inputs add contig QC, NanoStats read metrics, contig depth and
    circularity details, and pipeline checkpoints. ``dnaapler_file`` acts only as
    a signal to include contig information; its contents are not read.

    Args:
        output_report (FullPath): Destination JSON report path.
        input_reads (Optional[FullPath]): Reads path used when calculating QC with
            ``input_fasta``.
        input_fasta (Optional[FullPath]): Assembly path used for contig QC and
            circular-contig detection.
        nano_stats_file (Optional[FullPath]): NanoStats TSV to merge into read
            metrics.
        dnaapler_file (Optional[FullPath]): Signal that reorientation information
            should be included.
        depth_report_file (Optional[FullPath]): JSON depth report required when
            ``dnaapler_file`` is provided.
        pipeline_checkpoints (Optional[dict]): Workflow status values to add to the
            report.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """

    d = {
        "uont version": g['uont_version'],
        "input command": g['input_command'],
        "timestamp": datetime.datetime.now().isoformat(),
        "pipeline": {
            "assemblers_used": g['assemblers_used'] if 'assemblers_used' in g else [],
            "tool_versions": {}
        }

    }
    for key, value in g.items():
        if key.startswith('tool_version:'):
            d['pipeline']['tool_versions'][key.split(':')[1]] = value

    if input_reads and input_fasta:
        qc = job_get_qc_metrics(
            input_reads=input_reads,
            input_fasta=input_fasta,
        )
        d.update(qc)

    if nano_stats_file:
        nano_metrics = extract_nanostats_metrics(nano_stats_file)
        if 'reads' not in d:
            d['reads'] = {}
        d['reads'].update(nano_metrics)

    if dnaapler_file:
        if not depth_report_file:
            raise ValueError("depth_report_file must be provided if dnaapler_file is provided")
        circular_contigs = get_circular_contigs(input_contigs=input_fasta)
        d['contig_info'] = json.load(open(depth_report_file))
        for item in d['contig_info']:
            if item['contig'] in circular_contigs:
                item['circular'] = True
            else:
                item['circular'] = False
    
    if 'reads' in d and 'contigs' in d:
        d['genome_depth_estimate'] = d['reads']['reads_total_bases'] / d['contigs']['total_length']
    
    if pipeline_checkpoints:
        d['pipeline']['checkpoints'] = {k: str(v) for k, v in pipeline_checkpoints.items()}
        
    with open(output_report, "w") as O:
        json.dump(d, O, indent=4)
    


@return_job_status
@run_in_tempdir
def job_nanoplot(
    input_reads: FullPath,
    output_dir: FullPath,
    threads: int = 4,
    **kwargs
) -> JobStatus:
    """Generate a NanoPlot report from a BAM or gzipped FASTQ file.
    
    Args:
        input_reads (FullPath): Path to input FASTQ or BAM file with reads.
        output_dir (FullPath): Path where NanoPlot report will be written.
        threads (int): Number of threads to use. Defaults to 4.
        kwargs (dict[str, object]): Additional options for interface symmetry.
    Returns:
        JobStatus: ``SUCCESS`` when NanoPlot completes; ``FAILED`` if it raises an
            exception.
    """
    logging.info(f"Generating NanoPlot report for {input_reads}. Output directory: {output_dir}")
    g[f'tool_version:nanoplot'] = get_software_version('NanoPlot')
    filetype = get_filetype(input_reads)
    if filetype == "bam":
        cmd = f"NanoPlot --ubam {input_reads} -o {output_dir} -t {threads} --tsv_stats --no_static"
    elif filetype == "fastq.gz":
        cmd = f"NanoPlot --fastq {input_reads} -o {output_dir} -t {threads} --tsv_stats --no_static"
    else:
        raise ValueError(f"Unsupported file type for NanoPlot: {filetype}. Only BAM and FASTQ files are supported.")
    run_cmd(cmd)
    return JobStatus.SUCCESS

def get_fasta_dict(
    input_fasta: FullPath,
    first_word: bool = True,
) -> dict:
    """Read a FASTA file and return a dictionary mapping contig names to sequences.
    
    Args:
        input_fasta (FullPath): Path to input FASTA file.
        first_word (bool): Use only the first whitespace-delimited token from each
            header as the dictionary key. Defaults to ``True``.

    Returns:
        dict: Dictionary where keys are contig names and values are sequences.
    """
    fa_dict = OrderedDict()
    seq_name = ""

    for l in open(input_fasta):
        line = l.rstrip()
        if line=="": continue
        if line.startswith(">"):
            seq_name = line[1:]
            if first_word:
                seq_name = seq_name.split()[0]
            fa_dict[seq_name] = []
        else:
            fa_dict[seq_name].append(line)
    result = {}

    for seq in fa_dict:
        result[seq] = "".join(fa_dict[seq])
        result[seq] = result[seq].upper()
    return result

@run_in_tempdir
def job_split_fasta(
    input_fasta: FullPath,
    output_dir: FullPath,
    **kwargs
):
    """Write one FASTA file per contig in the output directory.

    Args:
        input_fasta (FullPath): Path to input FASTA file.
        output_dir (FullPath): Path where split FASTA files will be written.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.
    Returns:
        None
    """
    logging.info(f"Splitting FASTA file {input_fasta} into individual contig files. Output directory: {output_dir}")
    os.makedirs(output_dir, exist_ok=True)
    seq_dict = get_fasta_dict(input_fasta, first_word=False)
    

    for contig_name,seq in seq_dict.items():
        
        contig_file = os.path.join(output_dir, f"{contig_name.split()[0]}.fasta")
        with open(contig_file, "w") as O:
            O.write(f">{contig_name}\n{seq}\n")


@run_in_tempdir
def job_test_wf(
    input_reads: FullPath,
    output_dir: FullPath,
    threads: int = 4,
    min_read_depth: int = 25,
    max_contigs: int = 80,
    min_read_length: int = 1000,
    min_q_score: int = 12,
    genome_size: int = None,
    rmlst: bool = False,
    lab_id: str = None,
    link_id: str = None,
    link_directory: FullPath = None,
    save_filtered_reads: bool = False,
    save_unpolished_contigs: bool = False,
    **kwargs
):
    """Create deterministic fixture outputs for workflow tests.

    The job copies packaged assembly and report fixtures, splits the assembly into
    one file per contig, and optionally copies the supplied reads as filtered
    reads. Most workflow parameters are accepted only to match the production
    workflow interface and do not affect the generated fixtures.

    Args:
        input_reads (FullPath): Reads copied to the fixture output when
            ``save_filtered_reads`` is enabled.
        output_dir (FullPath): Directory where fixture outputs are written.
        save_filtered_reads (bool): Include ``filtered_reads.fastq.gz`` in the
            output. Defaults to ``False``.
        threads (int): Accepted for workflow compatibility and ignored.
        min_read_depth (int): Accepted for workflow compatibility and ignored.
        max_contigs (int): Accepted for workflow compatibility and ignored.
        min_read_length (int): Accepted for workflow compatibility and ignored.
        min_q_score (int): Accepted for workflow compatibility and ignored.
        genome_size (Optional[int]): Accepted for workflow compatibility and ignored.
        rmlst (bool): Accepted for workflow compatibility and ignored.
        lab_id (Optional[str]): Accepted for workflow compatibility and ignored.
        link_id (Optional[str]): Accepted for workflow compatibility and ignored.
        link_directory (Optional[FullPath]): Accepted for workflow compatibility and
            ignored.
        save_unpolished_contigs (bool): Accepted for workflow compatibility and
            ignored.
        kwargs (dict[str, object]): Additional options accepted for workflow
            compatibility and ignored.

    Returns:
        None
    """
    filtered_fastq = f"filtered.fastq.gz"
    shutil.copy(input_reads, filtered_fastq)
    os.mkdir("intermediate_assembly_files")
    
    polished_assembly_file = f"polished_assembly.fasta"
    run_report_file = f"run_report.json"
    output_temp_asm_dir = f"intermediate_assembly_files"
    shutil.copy(os.path.join(os.path.dirname(__file__), "data", "contigs.fasta"), polished_assembly_file)
    shutil.copy(os.path.join(os.path.dirname(__file__), "data", "run_report.json"), run_report_file)



    if not os.path.isdir(output_dir):
        os.makedirs(output_dir)

    split_contigs_dir = f"split_contigs"
    job_split_fasta(
        input_fasta=polished_assembly_file,
        output_dir=split_contigs_dir,
    )

        

    selected_outputs = {
        polished_assembly_file: f"{output_dir}/contigs.fasta",
        run_report_file: f"{output_dir}/run_report.json",
        output_temp_asm_dir: f"{output_dir}/intermediate_assembly_files",
        split_contigs_dir: f"{output_dir}/split_contigs",
    }
    



    if save_filtered_reads:
        selected_outputs[filtered_fastq] = f"{output_dir}/filtered_reads.fastq.gz"

    
    for src, dst in selected_outputs.items():
        logging.info(f"Copying {src} to {dst}")
        if os.path.isdir(src):
            shutil.copytree(src, dst, dirs_exist_ok=True)
        else:
            shutil.copy(src, dst)
