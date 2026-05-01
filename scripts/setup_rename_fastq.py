#!/usr/bin/env python3
import os
import csv
import gzip
import subprocess
from pathlib import Path
import argparse
import sys

SHORTREGION = {'California': 'CA', 'Florida': 'FL'}
# --------------------------------------------------
# Helper functions
# --------------------------------------------------

def read_config(config_path):
    """Read config.txt file and return dictionary of variables."""
    if not os.path.exists(config_path):
        print("Please create a config.txt file with the following variables:")
        print("FASTQSOURCE=/path/to/fastq/files")
        sys.exit(1)
    config = {}
    with open(config_path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            key, val = line.split("=", 1)
            config[key.strip()] = val.strip()
    return config


def ensure_dir(path):
    """Create directory if it doesn't exist."""
    os.makedirs(path, exist_ok=True)


def link_file(src, dest):
    """Create a symbolic link if dest doesn't exist."""
    if not dest.exists():
        dest.symlink_to(src)


def check_fastq_nonempty(fastq_path):
    """Check if gzipped FASTQ has at least 20 lines in first 100 records."""
    try:
        with gzip.open(fastq_path, "rt") as f:
            lines = sum(1 for _, _ in zip(f, range(500)))
        return lines >= 20 
    except Exception:
        return False


# --------------------------------------------------
# Main pipeline
# --------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Organize and symlink FASTQ files based on metadata table."
    )
    parser.add_argument(
        "--config",
        "-c",
        default="config.txt",
        help="Path to configuration file (default: config.txt)",
    )
    parser.add_argument(
        "--regions",
        "-r",
        nargs="+",
        default=["California", "Florida"],
        help="List of region codes to process (default: California Florida)",
    )
    
    args = parser.parse_args()

    config = read_config(args.config)
    
    FASTQSOURCE = config.get("FASTQSOURCE")
    METADATA = config.get("METADATA")

    if not FASTQSOURCE or not os.path.isdir(FASTQSOURCE):
        sys.exit("Please set FASTQSOURCE in config.txt to the path of FASTQ directory")

    if not METADATA or not os.path.isfile(METADATA):
        sys.exit("Please set METADATA in config.txt to the sample metadata TSV")

    FASTQSOURCE = Path(FASTQSOURCE).resolve()
    METADATA = Path(METADATA).resolve()

    # Read metadata (tab-delimited)
    metadata_entries = []
    with open(METADATA, newline="") as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            metadata_entries.append(row)

    # Track which samples are used
    all_used_samples = set()
    for marker in ["ITS", "16S"]:
        ensure_dir(marker)

        # Build normalized symlinks for raw files
        for file in (FASTQSOURCE / marker).glob("*.gz"):
            fname = file.name
            # Normalize Illumina naming convention
            # Example: Sample_ITS_S12_R1_001.fastq.gz → Sample_NoCode_L001_R1_001.fastq.gz
            import re
            outname = re.sub(
                fr"_{marker}_(S\d+)_(R[12])_001\.fastq\.gz",
                r"_NoCode_L001_\2_001.fastq.gz",
                fname,
            )
            outpath = Path(marker) / outname
            if not outpath.exists():
                link_file(file.resolve(), outpath)

        # Iterate over regions
        for location in args.regions:
            used_samples = set()
            # Maps original FixSampleID → SampleID_OTUtable when file matched via OTU name
            sample_id_override = {}
            region = SHORTREGION[location]
            region_dir = Path(f"region_{region}/{marker}")
            ensure_dir(region_dir)

            # Filter metadata rows matching this region
            region_rows = [
                r for r in metadata_entries
                if r.get("FixSampleID") and location == r.get("Location", "")
                and "Pos_Neg_control" not in r.get("Sample_or_ctrl", "")
            ]

            for row in region_rows:
                sample = row["FixSampleID"]
                if '_' in sample:
                    print(f"ERROR: sample {sample} has an underscore, this will cause amptk problems")

                otusample = row.get("SampleID_OTUtable", "")

                LEFT = f"{sample}_NoCode_L001_R1_001.fastq.gz"
                RIGHT = f"{sample}_NoCode_L001_R2_001.fastq.gz"
                LEFTOG = f"{otusample}_NoCode_L001_R1_001.fastq.gz"
                RIGHTOG = f"{otusample}_NoCode_L001_R2_001.fastq.gz"

                found_pair = False
                empty = False
                for (L, R) in [(LEFT, RIGHT), (LEFTOG, RIGHTOG)]:
                    if (Path(marker)/L).exists() and (Path(marker)/R).exists():
                        if check_fastq_nonempty(Path(marker)/L) and check_fastq_nonempty(Path(marker)/R):
                            # When matched via OTU name, use OTU name for dest so FixSampleID in
                            # metadata (updated below) matches the filename in the folder
                            dest_L = LEFTOG if L == LEFTOG else LEFT
                            dest_R = RIGHTOG if R == RIGHTOG else RIGHT
                            link_file(Path("../../") / marker / L, region_dir / dest_L)
                            link_file(Path("../../") / marker / R, region_dir / dest_R)
                            if L == LEFTOG and otusample:
                                sample_id_override[sample] = otusample
                                if '_' in otusample:
                                    print(f"ERROR: OTU sample {otusample} has an underscore, this will cause amptk problems")
                            found_pair = True
                            used_samples.add(sample)
                        else:
                            empty = True
                            print(f"NOTICE: Skipping {sample} {marker} {region}, empty R1/R2")
                        break

                if not found_pair and not empty:
                    print(f"ERROR: Missing files for sample {sample} marker {marker} in region {region}")
                    for f in [LEFT, RIGHT, LEFTOG, RIGHTOG]:
                        if not (Path(marker)/f).exists():
                            print(f"  notfound  {marker}/{f}")


            # Add control pools
            control_rows = [
                r for r in metadata_entries
                if "Pos_Neg_control" in r.get("Sample_or_ctrl", "")
            ]
            for r in control_rows:
                sample = r["FixSampleID"]
                if '_' in sample:
                    print(f"ERROR: sample {sample} has an underscore, this will cause amptk problems")
                oldsampleid = r.get("SampleID_OTUtable", "")

                LEFT = f"{sample}_NoCode_L001_R1_001.fastq.gz"
                RIGHT = f"{sample}_NoCode_L001_R2_001.fastq.gz"
                LEFTALT = f"{oldsampleid}_NoCode_L001_R1_001.fastq.gz"
                RIGHTALT = f"{oldsampleid}_NoCode_L001_R2_001.fastq.gz"
                candidates = [(LEFT, RIGHT), (LEFTALT, RIGHTALT)]
                found = False
                for (L, R) in candidates:
                    if (Path(marker)/L).exists() and (Path(marker)/R).exists():
                        if check_fastq_nonempty(Path(marker)/L) and check_fastq_nonempty(Path(marker)/R):
                            dest_L = LEFTALT if L == LEFTALT else LEFT
                            dest_R = RIGHTALT if R == RIGHTALT else RIGHT
                            link_file(Path("../../") / marker / L, region_dir / dest_L)
                            link_file(Path("../../") / marker / R, region_dir / dest_R)
                            if L == LEFTALT and oldsampleid:
                                sample_id_override[sample] = oldsampleid
                            found = True
                            used_samples.add(sample)
                        else:
                            print(f"NOTICE: Skipping control {sample}, empty R1/R2")
                        break
                if not found:
                    print(f"MINOR WARNING: Control pool {sample} or {oldsampleid} missing in {marker}")

            # Write metadata subset for region including control
            # When a sample was matched via SampleID_OTUtable, write that value as FixSampleID
            # so downstream tools can construct the correct filename from FixSampleID
            outmeta = Path(f"region_{region}/metadata_{marker}.tsv")
            with open(outmeta, "w", newline="") as outfh:
                writer = csv.DictWriter(outfh, fieldnames=metadata_entries[0].keys(), delimiter="\t")
                writer.writeheader()
                for r in metadata_entries:
                    sampid= r.get("FixSampleID", "")
                    loc = r.get("Location", "")
                    iscontrol = r.get("Sample_or_ctrl", "")
                    if location == loc or iscontrol == "Pos_Neg_control":
                        if sampid in used_samples:
                            all_used_samples.add(sampid)
                            if sampid in sample_id_override:
                                r = dict(r)
                                r["FixSampleID"] = sample_id_override[sampid]
                            writer.writerow(r)
                        elif iscontrol != "Pos_Neg_control":
                            print(f"ERROR: cannot find {sampid} {region} {marker} in used_samples.")
            

    # --------------------------------------------------
    # Check completeness: ensure all FixSampleID values were used
    # --------------------------------------------------
    all_samples = {r["FixSampleID"] for r in metadata_entries if r.get("FixSampleID")}
    unused = sorted(all_samples - all_used_samples)
    if unused:
        print(f"\nWARNING: Some metadata entries were not used:")
        for s in unused:
            print(f"  Unused: {s}")
    else:
        print("\nAll metadata entries accounted for ✅")


if __name__ == "__main__":
    argparse
    main()
