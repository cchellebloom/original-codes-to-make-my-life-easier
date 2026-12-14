#################### this is a standalone script designed to identify and characterize chimeric read pairs in paired-end sequencing data, particularly for chromosome conformation capture assays such as 3C, Hi-C, Micro-C, and other such data types. For the purposes of my particular work, I had a need to identify and mark read pairs that most likely belong to distal interacting regions, with the intention of retaining only those read pairs and removing all others. 
############ the script classifies read pairs (R1 and R2) as chimeric if they meet AT LEAST one of three criteria:
## Genomic distance (F): read mates map farther apart than a user-defined genomic distance threshold. we typically use 2000bp, though this is arbitrary.
## Atypical orientation (D): read mates have unconventional mapping orientations relative to each other, including same-strand or outward-facing alignments.
## Interchromosomal mapping (C): read mates map to different chromosomes. The tool also has the option to exclude interchromosomal interactions entirely from the output.

############ the script outputs a TSV file identifyin the read pairs as chimeric and reporting which criteria they met. Some may meet more than one.
############ the TSV file can be used to subset your data to keep only chimeric read pairs, aka the most likely distal genomic interactions.

### note: secondary and supplementary reads are not considered in this script. Future variations of the script will be able to work with such reads.

#############################################
#############################################


#!/usr/bin/env python3

import argparse
import csv
import time
import pysam
from itertools import groupby
from collections import Counter


def five_prime_position(read):
    """Return the 1-based aligned 5' genomic coordinate."""
    if read.is_reverse:
        return read.reference_end
    return read.reference_start + 1


def get_orientation(read1, read2):
    """Classify orientation in genomic order."""
    pos1 = five_prime_position(read1)
    pos2 = five_prime_position(read2)
    strand1 = "R" if read1.is_reverse else "F"
    strand2 = "R" if read2.is_reverse else "F"
    if strand1 == strand2:
        return strand1 + strand2
    if pos1 == pos2:
        return "ambiguous"
    if pos1 < pos2:
        return strand1 + strand2
    return strand2 + strand1


def classify_pair(read1, read2, args):
    """Calculate pair properties and classify chimeric pairs."""
    result = {
        "Chimeric": "not chimeric",
        "CriteriaMet": "",
        "Reason": "",
        "Chr1": read1.reference_name or "NA",
        "Chr2": read2.reference_name or "NA",
        "Pos1": "NA",
        "Pos2": "NA",
        "End1": "NA",
        "End2": "NA",
        "Strand1": "-" if read1.is_reverse else "+",
        "Strand2": "-" if read2.is_reverse else "+",
        "MAPQ1": read1.mapping_quality,
        "MAPQ2": read2.mapping_quality,
        "CIGAR1": read1.cigarstring or "NA",
        "CIGAR2": read2.cigarstring or "NA",
        "Orientation": "NA",
        "Distance": "NA",
        "Distance5prime": "NA",
        "MidpointDistance": "NA",
        "AlignmentGap": "NA",
        "Overlap": "NA",
        "ContactType": "NA"
    }

    # che3ck whether both mates are mapped
    if read1.is_unmapped or read2.is_unmapped:
        result["Reason"] = "unmapped_mate"
        return result

    # chekc that both alignments have valid reference spans
    if (
        read1.reference_end is None
        or read2.reference_end is None
        or read1.reference_end <= read1.reference_start
        or read2.reference_end <= read2.reference_start
    ):
        result["Reason"] = "invalid_alignment"
        return result

    #extract genomic coordinates
    start1 = read1.reference_start
    start2 = read2.reference_start
    end1 = read1.reference_end
    end2 = read2.reference_end
    result["Pos1"] = start1 + 1
    result["Pos2"] = start2 + 1
    result["End1"] = end1
    result["End2"] = end2

    # Evaluate interchromosomal interactions separately
    if read1.reference_id != read2.reference_id:
        result["ContactType"] = "trans"
    else:
        result["ContactType"] = "cis"

        # POS-to-POS dist. I think this is a good way to define separation distance of reads.
        distance = abs(start1 - start2)
        # strand-aware 5' dist
        distance5prime = abs(five_prime_position(read1) - five_prime_position(read2))
        # distance btw alignment midpoints
        midpoint1 = (start1 + end1) / 2
        midpoint2 = (start2 + end2) / 2
        midpoint_distance = abs(midpoint1 - midpoint2)
        # number of reference bases separating alignments
        alignment_gap = max(0, max(start1, start2) - min(end1, end2))
        # number of overlapping reference bases
        overlap = max(0, min(end1, end2) - max(start1, start2))
        orientation = get_orientation(read1, read2)
        result["Distance"] = distance
        result["Distance5prime"] = distance5prime
        result["MidpointDistance"] = midpoint_distance
        result["AlignmentGap"] = alignment_gap
        result["Overlap"] = overlap
        result["Orientation"] = orientation

    # optional MAPQ filtering
    if args.mapq is not None:
        if (
            read1.mapping_quality == 255
            or read2.mapping_quality == 255
        ):
            result["Reason"] = "MAPQ_unavailable"
            return result
        if (
            read1.mapping_quality < args.mapq
            or read2.mapping_quality < args.mapq
        ):
            result["Reason"] = "low_MAPQ"
            return result

    # classify interchromosomal interactions. we will make it optional to keep them or not.
    if result["ContactType"] == "trans":
        if args.exclude_trans:
            result["Reason"] = "trans_excluded"
        else:
            result["Chimeric"] = "chimeric"
            result["CriteriaMet"] = "C"
            result["Reason"] = "passed"
        return result

    # select the distance metric
    distance_metrics = {
        "pos": result["Distance"],
        "5prime": result["Distance5prime"],
        "midpoint": result["MidpointDistance"]
    }
    selected_distance = distance_metrics[args.distance_metric]

    # evaluate min dist
    if selected_distance < args.min_distance:
        result["Reason"] = "below_min_distance"
        return result

    # evaluate min alignment gap
    if result["AlignmentGap"] < args.min_gap:
        result["Reason"] = "below_min_gap"
        return result

    # optionally exclude overlapping alignments
    if args.exclude_overlap and result["Overlap"] > 0:
        result["Reason"] = "overlapping_alignments"
        return result

    criteria = []
    # criterion D: atypical orientation
    if result["Orientation"] in ("FF", "RR", "RF"):
        criteria.append("D")
    # criterion F: long genomic distance
    if selected_distance > args.distance:
        criteria.append("F")
    # final classification
    if criteria:
        result["Chimeric"] = "chimeric"
        result["CriteriaMet"] = ",".join(criteria)
        result["Reason"] = "passed"
    else:
        result["Reason"] = "no_chimeric_criteria"
    return result


def process_alignments(args):
    start_time = time.time()
    stats = Counter()
    criteria_stats = Counter()
    orientation_stats = Counter()
    columns = [
        "QueryName",
        "Chimeric",
        "CriteriaMet",
        "Reason",
        "Chr1","Pos1","End1","Strand1","MAPQ1","CIGAR1",
        "Chr2","Pos2","End2","Strand2","MAPQ2","CIGAR2",
        "ContactType",
        "Orientation",
        "Distance",
        "Distance5prime",
        "MidpointDistance",
        "AlignmentGap",
        "Overlap",
        "R1Secondary",
        "R2Secondary",
        "R1Supplementary",
        "R2Supplementary",
        "TotalAlignments"
    ]
    print("Processing alignments...")
    mode = "r" if args.input_file.lower().endswith(".sam") else "rb"
    with pysam.AlignmentFile(args.input_file, mode) as infile, \
         open(args.output_file, "w", newline="") as outfile:
        writer = csv.DictWriter(
            outfile,
            fieldnames=columns,
            delimiter="\t",
            restval="NA"
        )
        writer.writeheader()

        # process all alignments sharing a query name together
        for qname, group in groupby(
            infile.fetch(until_eof=True),
            key=lambda read: read.query_name
        ):
            reads = list(group)
            stats["total_templates"] += 1
            ### identify primary alignments
            primary = [
                read for read in reads
                if not read.is_secondary
                and not read.is_supplementary]
            ### identify primary R1 and R2
            r1 = [
                read for read in primary
                if read.is_paired
                and read.is_read1
                and not read.is_read2]
            r2 = [
                read for read in primary
                if read.is_paired
                and read.is_read2
                and not read.is_read1]

            ### record supplementary and secondary alignments
            alignment_counts = {
                "R1Secondary": sum(
                    read.is_read1 and read.is_secondary
                    for read in reads
                ),
                "R2Secondary": sum(
                    read.is_read2 and read.is_secondary
                    for read in reads
                ),
                "R1Supplementary": sum(
                    read.is_read1 and read.is_supplementary
                    for read in reads
                ),
                "R2Supplementary": sum(
                    read.is_read2 and read.is_supplementary
                    for read in reads
                ),
                "TotalAlignments": len(reads)
            }

            if any(read.is_supplementary for read in reads):
                stats["templates_with_supplementary"] += 1
            if any(read.is_secondary for read in reads):
                stats["templates_with_secondary"] += 1

            ### require exactly one primary alignment per mate. In this version, not worrying about secondary or supplementary reads.
            if len(r1) != 1 or len(r2) != 1 or len(primary) != 2:
                if len(r1) > 1 or len(r2) > 1:
                    reason = "multiple_primary_alignments"
                elif len(r1) == 0 or len(r2) == 0:
                    reason = "missing_primary_mate"
                else:
                    reason = "unexpected_primary_alignments"
                stats[reason] += 1
                stats["not_chimeric"] += 1
                result = {
                    "QueryName": qname,
                    "Chimeric": "not chimeric",
                    "CriteriaMet": "",
                    "Reason": reason
                }
                result.update(alignment_counts)
                writer.writerow(result)
                continue

            stats["complete_primary_pairs"] += 1
            # classify primary read pair
            result = classify_pair(r1[0], r2[0], args)
            result["QueryName"] = qname
            result.update(alignment_counts)
            writer.writerow(result)

            # collect statistics
            stats[result["Reason"]] += 1
            if result["Orientation"] != "NA":
                orientation_stats[result["Orientation"]] += 1
            if result["Chimeric"] == "chimeric":
                stats["chimeric"] += 1
                for criterion in result["CriteriaMet"].split(","):
                    criteria_stats[criterion] += 1
                if result["ContactType"] == "cis":
                    stats["chimeric_cis"] += 1
                else:
                    stats["chimeric_trans"] += 1
            else:
                stats["not_chimeric"] += 1

    elapsed_time = time.time() - start_time

    print("\nProcessing complete")
    print("-" * 50)

    print(f"Total templates: {stats['total_templates']}")
    print(f"Complete primary pairs: {stats['complete_primary_pairs']}")
    print(f"Chimeric pairs: {stats['chimeric']}")
    print(f"Not retained: {stats['not_chimeric']}")
    print(f"Chimeric cis pairs: {stats['chimeric_cis']}")
    print(f"Chimeric trans pairs: {stats['chimeric_trans']}")

    print("\nChimeric criteria:")
    print(f"Different chromosomes (C): {criteria_stats['C']}")
    print(f"Atypical orientation (D): {criteria_stats['D']}")
    print(f"Long distance (F): {criteria_stats['F']}")

    print("\nAlignment characteristics:")
    print(f"Templates with secondary alignments: {stats['templates_with_secondary']}")
    print(f"Templates with supplementary alignments: {stats['templates_with_supplementary']}")

    print("\nCis orientations:")

    for orientation, count in sorted(orientation_stats.items()):
        print(f"{orientation}: {count}")

    print("\nExclusion reasons:")

    exclusion_reasons = [
        "missing_primary_mate",
        "multiple_primary_alignments",
        "unexpected_primary_alignments",
        "unmapped_mate",
        "invalid_alignment",
        "low_MAPQ",
        "MAPQ_unavailable",
        "trans_excluded",
        "below_min_distance",
        "below_min_gap",
        "overlapping_alignments",
        "no_chimeric_criteria"
    ]

    for reason in exclusion_reasons:
        print(f"{reason}: {stats[reason]}")

    print(f"\nOutput: {args.output_file}")
    print(f"Elapsed time: {elapsed_time:.2f} seconds")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Classify chimeric primary read pairs."
    )
    parser.add_argument(
        "input_file",
        help="Query-name sorted or collated SAM/BAM file"
    )
    parser.add_argument(
        "output_file",
        help="Output TSV file"
    )
    parser.add_argument(
        "--distance",
        type=int,
        default=2000,
        help="Long-distance threshold in bp (default: 2000)"
    )
    parser.add_argument(
        "--min-distance",
        type=int,
        default=0,
        help="Minimum intrachromosomal distance in bp (default: 0)"
    )
    parser.add_argument(
        "--min-gap",
        type=int,
        default=0,
        help="Minimum gap between aligned intervals (default: 0)"
    )
    parser.add_argument(
        "--distance-metric",
        choices=["pos", "5prime", "midpoint"],
        default="pos",
        help="Distance metric to use (default: pos)"
    )
    parser.add_argument(
        "--mapq",
        type=int,
        default=None,
        help="Minimum MAPQ required for both mates"
    )
    parser.add_argument(
        "--exclude-trans",
        action="store_true",
        help="Exclude interchromosomal interactions"
    )
    parser.add_argument(
        "--exclude-overlap",
        action="store_true",
        help="Exclude overlapping intrachromosomal alignments"
    )
    args = parser.parse_args()

    if min(args.distance, args.min_distance, args.min_gap) < 0:
        parser.error("Distance thresholds must be nonnegative.")

    if args.mapq is not None and not 0 <= args.mapq <= 254:
        parser.error("MAPQ threshold must be between 0 and 254.")

    process_alignments(args)



#################################################################################### Usage examples:
## based on original criteria (defaults)
#python findchimera.py aligned_name.bam aligned_chimera.tsv
## require min dist of 100bp
#python findchimera.py aligned_name.bam aligned_chimera.tsv --min-distance 100
## exclude all overlapping alignments
#python findchimera.py aligned_name.bam aligned_chimera.tsv --exclude-overlap
## require at least 20bp of separation between aligned intervals
#python findchimera.py aligned_name.bam aligned_chimera.tsv --min-gap 20
## exclude all interchromosomal interactions
#python findchimera.py aligned_name.bam aligned_chimera.tsv --exclude-trans
## change the distance metric. the below uses the strand-aware 5' genomic positions instead of the SAM POS coords for both distance thresholds:
#python findchimera.py aligned_name.bam aligned_chimera.tsv --distance-metric 5prime
## multiple parameters
#python findchimera.py aligned_name.bam aligned_chimera.tsv --distance 2000 --min-distance 100 --min-gap 1 --mapq 20
