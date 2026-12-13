#!/usr/bin/env python3
"""Generate and optionally submit pairwise MAGeCK comparison commands."""

import argparse
import os
import shlex
import shutil
import subprocess as sb
import sys
from itertools import permutations

import pandas as pd


def q(value: str) -> str:
    return shlex.quote(str(value))


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate MAGeCK pairwise comparison commands")
    parser.add_argument("-d", "--DIR", required=True, help="Project working directory")
    parser.add_argument("-l", "--library", required=True, help="sgRNA library annotation file")
    parser.add_argument("-c", "--controlid", required=True, help="Control sgRNA ID file")
    parser.add_argument("-n", "--prefix", required=True, help="Output prefix, e.g. TF")
    parser.add_argument("-p", "--parallel", type=int, required=True, help="Number of parallel MAGeCK jobs")
    parser.add_argument("-m", "--metadata", default=None, help="Path to meta.data.csv (default: DIR/meta.data.csv)")
    parser.add_argument("--submit", action="store_true",
                        help="Run the job automatically. Submits run.slurm with sbatch when "
                             "Slurm is available; when sbatch is missing or the submission "
                             "fails, runs the same script with bash instead.")
    parser.add_argument("--nodelist", default=None, help="Slurm nodelist (e.g. node2), omit if not needed")
    parser.add_argument("--partition", default=None, help="Slurm partition name (omit to use the cluster default)")
    parser.add_argument("--python", default=sys.executable,
                        help="Python executable to embed in generated commands "
                             "(default: the interpreter running this script, so the "
                             "commands always use the same environment; pass e.g. "
                             "'python3' if that absolute path does not exist on the "
                             "compute nodes)")
    parser.add_argument("--mageck-wrapper", default=None, help="Path to mageck.py wrapper")
    parser.add_argument("--with-postprocess", action="store_true",
                        help="After parallel count/test jobs, also run postprocess.py "
                             "(merge counts + per-sample library QC + per-comparison "
                             "MAGeCKFlute reports). Off by default; enable it when you "
                             "want the one-command end-to-end run (e.g. via demo_run.sh).")
    args = parser.parse_args()

    DIR = os.path.abspath(args.DIR)
    library = os.path.abspath(args.library)
    controlid = os.path.abspath(args.controlid)
    prefix = args.prefix
    parallel = args.parallel

    # Thread budget: the smaller of 16 and half the available CPUs. MAGeCK
    # count/test have no threading option, so each job is single-threaded and
    # the number of concurrent jobs equals the total thread count of this stage.
    available = os.cpu_count() or 1
    half = max(1, available // 2)
    budget = min(half, 16)
    if parallel > budget:
        print(f"[WARN] requested -p {parallel}; using {budget} instead "
              f"(thread budget: smaller of 16 and half of {available} CPUs).")
        parallel = budget

    script_dir = os.path.dirname(os.path.abspath(__file__))
    mageck_wrapper = args.mageck_wrapper or os.path.join(script_dir, "mageck.py")

    print(f"library is: {library}")
    print(f"control_id is: {controlid}")
    print(f"python interpreter is: {sys.executable}")
    path_python = shutil.which("python")
    if path_python:
        try:
            probe = sb.run([path_python, "-c", "import sys; print(sys.version_info[0])"],
                           capture_output=True, text=True, timeout=30)
            major = probe.stdout.strip()
        except (OSError, sb.SubprocessError):
            major = ""
        if major and major != "3":
            print(f"[WARN] `python` on PATH is {path_python} (Python {major}), which is not the "
                  f"interpreter running this script. The generated commands use "
                  f"{sys.executable}, so they are not affected - but on this machine always "
                  f"start the scripts with `python3`.")

    metadata_path = args.metadata or os.path.join(DIR, "meta.data.csv")
    print(f"metadata is: {metadata_path}")
    meta_data = pd.read_csv(metadata_path)

    required_cols = {"sample_name", "sample_number", "group_name"}
    missing = required_cols - set(meta_data.columns)
    if missing:
        raise ValueError(f"{metadata_path} is missing required columns: {sorted(missing)}")

    group_list = meta_data["group_name"].dropna().unique()
    print("group list is:")
    print(list(group_list))

    group_permutations = list(permutations(group_list, 2))
    cutadapt_path = os.path.join(DIR, "cutadapt")
    command_file = os.path.join(DIR, "commands.sh")

    if os.path.exists(command_file):
        os.remove(command_file)

    generated = 0
    for group_control, group_treatment in group_permutations:
        control_samples = meta_data.loc[meta_data["group_name"] == group_control, "sample_name"].tolist()
        treatment_samples = meta_data.loc[meta_data["group_name"] == group_treatment, "sample_name"].tolist()

        name_control = ",".join(control_samples)
        name_treatment = ",".join(treatment_samples)
        comparison_name_for_labels = f"{name_control}--{name_treatment}"

        control_fastqs = meta_data.loc[meta_data["group_name"] == group_control, "sample_number"].apply(
            lambda x: os.path.join(cutadapt_path, f"{x}_1.trm.fq.gz")
        ).tolist()
        treatment_fastqs = meta_data.loc[meta_data["group_name"] == group_treatment, "sample_number"].apply(
            lambda x: os.path.join(cutadapt_path, f"{x}_1.trm.fq.gz")
        ).tolist()
        all_fastqs = ",".join(control_fastqs + treatment_fastqs)

        output_dir = os.path.join(DIR, f"{prefix}_{group_treatment}.vs.{group_control}")
        volcano_file = os.path.join(output_dir, "VolcanoView.pdf")

        if not os.path.exists(volcano_file):
            cmd = " ".join([
                q(args.python),
                q(mageck_wrapper),
                "-p", q(prefix),
                "-l", q(library),
                "-c", q(controlid),
                "-d", q(DIR),
                "-g", q(f"{group_control},{group_treatment}"),
                "-n", q(comparison_name_for_labels),
                "-i", q(all_fastqs),
                ">", q(os.path.join(DIR, f"{group_treatment}.vs.{group_control}.log")), "2>&1",
            ])
            with open(command_file, "a", encoding="utf-8") as cmd_file:
                cmd_file.write(cmd + "\n")
            generated += 1
            print(f"Generated command for {group_treatment} vs {group_control}")

    if generated == 0:
        print(f"\n所有 {len(group_permutations)} 对比较的 VolcanoView.pdf 已存在，无需生成新命令。")
        print(f"如需重新运行，请删除对应的输出目录后重试。")
        return

    nodelist_line = f"#SBATCH --nodelist={args.nodelist}\n" if args.nodelist else ""
    # Partition is cluster-specific. Only emit the line when the user opts in;
    # otherwise let Slurm use the cluster's default partition.
    partition_line = f"#SBATCH --partition={args.partition}\n" if args.partition else ""
    postprocess_script = os.path.join(script_dir, "postprocess.py")
    # Post-processing runs serially AFTER all parallel MAGeCK jobs finish:
    #   - merge all comparison count tables -> all_samples.count.txt
    #   - run per-sample library QC (plot_library_qc.py --all)
    #   - run per-comparison MAGeCKFlute report (each comparison dir's run_flute.sh)
    # Only appended when --with-postprocess is given (e.g. via demo_run.sh);
    # a bare `screening_run_all.py --submit` runs count/test only.
    # Because postprocess.py now defaults to merging only, pass --qc --flute here
    # so the one-command end-to-end path still produces library QC and MAGeCKFlute
    # reports in addition to all_samples.count.txt.
    postprocess_line = ""
    postprocess_cmd = ""
    if args.with_postprocess:
        postprocess_cmd = " ".join([
            q(args.python), q(postprocess_script),
            "-d", q(DIR), "-n", q(prefix),
            "--qc", "--flute",
        ])
        postprocess_line = f"""
# --- Post-processing: merge counts, library QC, MAGeCKFlute reports ---
{postprocess_cmd}
"""
    slurm_content = f"""#!/bin/bash
#SBATCH -J {prefix}
#SBATCH -o {DIR}/%j.%x.out
#SBATCH -e {DIR}/%j.%x.err
{partition_line}#SBATCH --cpus-per-task={parallel}
{nodelist_line}
set -euo pipefail

parallel --jobs {parallel} < {command_file}
{postprocess_line}"""

    slurm_file = os.path.join(DIR, "run.slurm")
    with open(slurm_file, "w", encoding="utf-8") as f:
        f.write(slurm_content)

    os.chmod(command_file, 0o750)
    os.chmod(slurm_file, 0o750)

    print(f"\nGenerated {generated} commands")
    print(f"command script generated at:\n{command_file}\n")
    print(f"job script generated at:\n{slurm_file}\n")

    # Always show both ways of running the job. Apart from the #SBATCH comment
    # lines, run.slurm is plain bash, so `bash run.slurm` reproduces the whole
    # run (parallel count/test + post-processing) on a machine without Slurm.
    bar = "=" * 74
    print(bar)
    print("How to run")
    print(bar)
    print("  1) On a machine with Slurm:")
    print(f"       sbatch {slurm_file}")
    print("\n  2) On a machine WITHOUT Slurm - run the same script with bash")
    print("     (it contains the same count/test and post-processing steps):")
    print(f"       bash {slurm_file}")
    print("\n     Equivalent, stage by stage:")
    print(f"       {'count + test, in parallel:':<30}parallel --jobs {parallel} < {command_file}")
    print(f"       {'count + test, sequential:':<30}bash {command_file}")
    if postprocess_cmd:
        print(f"       {'merge + QC + MAGeCKFlute:':<30}{postprocess_cmd}")
    print(bar + "\n")

    if not args.submit:
        print("Nothing was submitted. Re-run with --submit to run it automatically")
        print("(sbatch when Slurm is available, bash otherwise).")
        return

    sbatch = shutil.which("sbatch")
    if sbatch is None:
        # No Slurm on this machine. run.slurm is an ordinary bash script apart
        # from its #SBATCH comments, so run it directly instead of giving up.
        print("WARNING: 'sbatch' not found - this machine has NO Slurm workload manager.")
        print(f"         Running the job with bash instead: {slurm_file}")
        print("=" * 74, flush=True)
        sb.run(["bash", slurm_file], check=True)
        print("=" * 74)
        print("Job finished.")
        return

    print("Submitting Slurm job")
    try:
        sb.run([sbatch, slurm_file], check=True)
    except (sb.CalledProcessError, OSError) as exc:
        # sbatch exists but the submission was rejected (no partition available,
        # account/QOS problem, controller unreachable, ...). Fall back to bash,
        # which runs exactly the same steps.
        print("\n" + "=" * 74)
        print("WARNING: 'sbatch' failed, the job was NOT submitted.")
        print(f"         {exc}")
        print(f"         Falling back to bash: {slurm_file}")
        print("=" * 74, flush=True)
        sb.run(["bash", slurm_file], check=True)
        print("=" * 74)
        print("Job finished.")
        return


if __name__ == "__main__":
    main()
