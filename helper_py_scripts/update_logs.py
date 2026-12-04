#!/usr/bin/env python3
"""One table (one row per pool) of the stats of STARsolo, Picard and the
demultiplexing, read from each pool's output files.

Needs:

- ``--map_file``: a map file, the columns of the table and where each
  value is in the tools' files (default: the repo's
  ``Final_out_MAP_2_7_10a_latest_CAVATICA.tsv``)
- ``--bam_dir`` and ``--bam_struct``: where each pool's STARsolo outputs are
- ``--samples``: the pools
- at least one output to compile (``--ss_l``, ``--ss_g_s``, ``--pc_gc``,
  ...); an output whose flag isn't given is left empty

Optional:

- ``--picard_dir`` (and ``--pc_struct``): Picard's outputs
- ``--cr_summ``: cellranger(-arc)'s ``summary.csv`` of each pool, in
  ``--bam_dir`` / ``--bam_struct`` (e.g. ``<sample>/``); use with a
  cellranger map (``Cellranger_map.tsv``)
- ``--demul_dir``, ``--dem_struct`` and ``--dem_info``: the demultiplex info
  of each pool (``<pool>_final_info.tsv`` of rule 'demux_final')
- ``--common_annotations``: the h5ad annotation JSON
  (``schema/demul_samples_annotate_h5ad.schema.json``), for extra columns
  (``columnInLogs``) and the demultiplex version of each pool. Needs
  ``--wet_lab_file`` when its columns look up the wet lab file
- ``--swap_correct`` and ``--donorName_correct``: rename the donors in the
  demultiplex counts; need ``--common_annotations``, which names their
  columns (``swap_correction_df``, ``individualID_conv_df``)

Without ``--common_annotations`` the table has the pool name
(``LAB SAMPLE SAMPLE``) and the map file's columns.

The demultiplexing columns of a map are ``<prog> <prefix>DEMUX`` (the
basic stats) and ``<prog> <prefix>DEMUX_CS`` / ``DEMUX_VS`` (hashsolo's and
vireo's), e.g. ``STARsolo DEMUX_VS``, or ``CELLRANGER GEX_DEMUX_VS`` and
``ATAC_DEMUX_VS`` for multiome, whose vireo stats are named by modality
(``Doublets #cells_vs_cdna``, ``..._atac``). Each tool's doublet and
negative percentages, demultiplexed cells and retention are added to them.

Example::

    python3 update_logs.py -o All_logs.tsv \
        -b STARsolo_bams/ --bam_struct 'Sample_<sample>*/' --ss_l --ss_g_s \
        --samples P1 P2
"""

from __future__ import annotations
import pandas as pd
import os, json, logging, re, sys
import numpy as np
from time import sleep
import argparse, warnings # errno
from demultiplex_helper_funcs import (
    process_columns, auto_read, 
    has_wet_lab_value_column,
    get_demux_paths, final_demultiplex_version,
    # process_swap_correction,
    get_filename, write_logs,
    apply_donor_renaming
)
from jsonschema import Draft202012Validator
from pathlib import Path


log_file = f"{Path(sys.argv[0]).stem}.log"
# Schema of the annotations (--common_annotations)
ANNOT_SCHEMA = Path(__file__).resolve().parent.parent / "schema" / "demul_samples_annotate_h5ad.schema.json"
# Map file used without --map_file
DEFAULT_MAP = Path(__file__).resolve().parent.parent / "Final_out_MAP_2_7_10a_latest_CAVATICA.tsv"
# Column of the pool name, written with or without annotations
SAMPLE_COL = ("LAB", "SAMPLE", "SAMPLE")
logger = logging.getLogger(__name__) # File only (DEFAULT)

# Prevent duplicate messages via the root logger
logger.propagate = True


def setup_logging(verbose: int):
    level = {
        0: logging.ERROR,
        1: logging.WARNING,
        2: logging.INFO, 
        3: logging.DEBUG,
        }.get(verbose, logging.INFO)

    logging.basicConfig(
        level=level, filename=log_file,
        format="%(name)s - %(asctime)s - %(levelname)s - %(message)s",
        filemode='w',
    )


# This function is used to caluclate ratios like doublet pct and negative pct
def calc_ratio(numer, denom):
    ratios = []
    for i in range(len(numer)):
        ratios.append(int(numer[i])/int(denom[i]))
        
    return ratios


def _parse_job_times(times: pd.Series) -> tuple[pd.Series, pd.Series]:
    """Times of STAR's log ('2025-05-13 19:51:55', or 'May 13 19:51:55'
    without a year, which this script writes as 'May/13/19:51:55') and
    whether each one had a year."""
    times = times.astype(str).str.strip().str.replace("/", " ")
    with_year = pd.to_datetime(times, format="%Y-%m-%d %H:%M:%S", errors="coerce")
    no_year = pd.to_datetime(times, format="%b %d %H:%M:%S", errors="coerce")
    return with_year.fillna(no_year), with_year.notna()


def star_run_time(start: pd.Series, finish: pd.Series) -> pd.Series:
    """STARsolo's run time (finish - start) as HH:MM:SS (hours can be > 24).

    Empty when a time is missing or can't be parsed. Times without a year
    that finish "before" they start crossed a new year.
    """
    start_t, start_has_year = _parse_job_times(start)
    finish_t, finish_has_year = _parse_job_times(finish)
    run_time = finish_t - start_t
    new_year = (run_time < pd.Timedelta(0)) & ~start_has_year & ~finish_has_year
    run_time[new_year] += pd.Timedelta(days=365)

    def hhmmss(t):
        if pd.isna(t) or t < pd.Timedelta(0):
            return ""
        secs = int(t.total_seconds())
        return f"{secs // 3600:02d}:{secs % 3600 // 60:02d}:{secs % 60:02d}"

    return run_time.map(hhmmss)


_DEMUX_TOOL = re.compile(r"^(.*)DEMUX_(CS|VS)$")


def demux_tool_columns(columns) -> list[tuple[str, str, str, str]]:
    """(prog, basic sub_prog, tool sub_prog, tool tag) of each demultiplexing
    tool in the table, e.g. ('STARsolo', 'DEMUX', 'DEMUX_VS', 'VS') or
    ('CELLRANGER', 'GEX_DEMUX', 'GEX_DEMUX_VS', 'VS'): the tool's columns
    whose doublets and the basic stats' starting cells are both there."""
    cols = set(map(tuple, columns))
    found = []
    for prog, sub_prog, metric in columns:
        m = _DEMUX_TOOL.match(sub_prog)
        if not m or metric != f"N_DOUBLET_CELLS_{m.group(2)}":
            continue
        basic = f"{m.group(1)}DEMUX"
        if (prog, basic, "N_CELLS_START") in cols:
            found.append((prog, basic, sub_prog, m.group(2)))
    return found


def get_all_columns(map_df: pd.DataFrame, 
    new_cols_to_add: list[list[str]]) -> pd.DataFrame:

    # Skip description (as present in the OG log files)
    # Reorder columns
    cols = map_df.iloc[:, [2, 3, 1]] 
    if new_cols_to_add:
        cl = pd.DataFrame(new_cols_to_add, columns=list(cols.columns.values))
        # cl = cl.append(cols, ignore_index=True) # DEPRACATED
        cl = pd.concat([cl, cols], ignore_index=True, axis=0)

        # Change column header order to: curr_val, sub_prog, prog so that the output file looks like:
        #Prog
        #Sub_prog
        #curr_val

        #eg:
        #STARsolo
        #GENE_SUMM
        #N_READS
        return cl
    else:
        return cols



def get_argument_parser():
    """Generate and return argument parser."""

    parser = argparse.ArgumentParser(description="Compile all the files to combine all stats. NOTE: For all optional files (including all folder structures), if parameter is present but no value is \
        provided then values will be used as described by the defaults in respective help message. Folder structures for STARsolo output and PICARD is assumed to be the same, by default. \
        For optional files, the only required value is that of the parent folder.")

    # OLD STYLE
    # parser.add_argument('samples', nargs='+', help="List of samples. This will be the prefix(es) for all the name(s) of the output file(s)")
    # New preferred argument
    parser.add_argument(
        "--samples", nargs='+',
        help="Preferred: List of samples or File (comma separated and with headers). This will be the prefix(es) for all the name(s) of the output file(s). \
            describing which version of demultiplexing result to use per each pool. Absence of this \
            parameter is treated as each pool fetches data from the same dir"
    )

    # Old deprecated positional argument
    parser.add_argument(
        "samples_deprecated",
        nargs="*",  # makes it optional
        help=argparse.SUPPRESS  # hide from help output
    )
    parser.add_argument('-d', '--demul_dir', default=None,
        help="Directory (comma-sep) containing the demultiplex info files (--dem_info). "
        "With --common_annotations and --swap_correct, each pool's directory comes from "
        "its demultiplex version ('demultiplex_paths') instead")

    # Optional parameters
    parser.add_argument('-m', '--map_file', help="Mapping file that contains info on the headers in the output. "
        f"DEFAULT: {DEFAULT_MAP}", default=str(DEFAULT_MAP))
    parser.add_argument('-o', '--output_file', help="output file. DEFAULT: <current working directory>/All_logs.tsv", default=os.path.join(os.getcwd(),"All_logs.tsv"))
    parser.add_argument('-b', '--bam_dir', help="Directory containing bam file(s). DEFAULT: current working directory", default=os.getcwd())
    parser.add_argument('-p', '--picard_dir', nargs='?', help="Directoy containing PICARD outputs. DEFAULT: current working directory", 
        const=os.getcwd(), default=None)
    
    parser.add_argument('--bam_struct', help="Regex to identify bam file(s) for the give sample(s). NOTE: In the regex, <sample> denotes where to insert the sample name(s) \
        provided to this script. DEFAULT: \"<current_working_dir>/<sample>/\"", default=os.path.join(os.getcwd(), "<sample>/"))
    parser.add_argument('--pc_struct', nargs='?', help="Regex to identify picard file(s) for the give sample(s). NOTE: In the regex, <sample> denotes where to insert the sample name(s) \
        provided to this script. DEFAULT: \"<current_working_dir>/<sample>/\"",const=os.path.join(os.getcwd(), "<sample>/"), 
        default=None)
    parser.add_argument('--dem_struct', nargs='?', help="Regex to identify demultiplex info containing file(s) for the give sample(s). NOTE: In the regex, <sample> denotes where to insert the sample name(s) \
        provided to this script. DEFAULT: \"<current_working_dir>/<sample>\"", const=os.path.join(os.getcwd(), "<sample>"),
        default=None)
    parser.add_argument('--ss_l', nargs='?', help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Log.final.out\"", const="_Log.final.out", default=None)
    parser.add_argument('--pc_gc', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_summary_metrics.txt\"", const="_summary_metrics.txt", default=None)
    parser.add_argument('--pc_rs', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_rnaseq_metrics.txt\"", const="_rnaseq_metrics.txt", default=None)
    parser.add_argument('--ss_g_f', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Solo.out/Gene/Features.stats\"", const="_Solo.out/Gene/Features.stats", default=None)
    parser.add_argument('--ss_gf_f', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Solo.out/GeneFull/Features.stats\"", const="_Solo.out/GeneFull/Features.stats", default=None)
    parser.add_argument('--ss_g_s', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Solo.out/Gene/Summary.csv\"", const="_Solo.out/Gene/Summary.csv", default=None)
    parser.add_argument('--ss_gf_s', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Solo.out/GeneFull/Summary.csv\"", const="_Solo.out/GeneFull/Summary.csv", default=None)
    parser.add_argument('--ss_bc', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_Solo.out/Barcodes.stats\"", const="_Solo.out/Barcodes.stats", default=None)
    parser.add_argument('--cr_summ', nargs='?',  help="Suffix of cellranger's (or cellranger-arc's) summary, found in --bam_dir / --bam_struct. "
        "Absence of this parameter is treated as not intended in the compilation. DEFAULT: \"summary.csv\"", const="summary.csv", default=None)
    parser.add_argument('--dem_info', nargs='?',  help="Suffix for the output (if not the same as the default one). Absence of this parameter is treated as not intended in the compilation. \
        DEFAULT: \"_STARsolo_info.tsv\"", const="_STARsolo_info.tsv", default=None)
    parser.add_argument('--common_annotations', nargs='?', help="Optional json file that has extra annotations (columns with 'columnInLogs'). \
    Validated against schema/demul_samples_annotate_h5ad.schema.json. Without it, the output has the pool name and the map file's columns. \
    DEFAULT (flag without a value): demul_samples_annotate_h5ad.json", const="demul_samples_annotate_h5ad.json", default=None
    )
    parser.add_argument('--swap_correct', nargs='?', help="A csv or tsv file containing final swap corrected information. Will utilize info from here to figure which version of demultiplexing \
    was finally used for confirming donor assignments. Needs --common_annotations ('swap_correction_df' names its columns).", const="final_swap_correction.csv", default=None
    )
    parser.add_argument('-w', '--wet_lab_file', help="Path to file that contains either/all of: HTO info for each set, annotations, etc."
    )
    parser.add_argument('--donorName_correct', help="A csv file that contains old name and the new name. "
        "Needs --common_annotations ('individualID_conv_df' names its columns)", dest='donName_conv_df')
    parser.add_argument('--verbose', '-v', action='count', default=0, 
        help="Increase output verbosity, default is ERROR and above "
        "(e.g. default for ERROR, -v for WARNING, -vv for INFO, -vvv for DEBUG)"
    )

    return parser



def main():
    """Main entry point"""

    # Parse arguments
    parser = get_argument_parser()
    args = parser.parse_args()
    
    setup_logging(args.verbose)

    # Parse all values
    bam_dir = args.bam_dir
    pic_dir = args.picard_dir
    dem_dir = args.demul_dir
    samples = args.samples if args.samples else args.samples_deprecated

    # Set Defaults
    df = None # Default - Wet Lab File is not provided
    swap_corr_df = None # Default - Swap Correction file is not provided
    donName_conv_df = None # Default - Donor Name conversion file is not provided
    donor_map = None # Default - Donor map
    donName_map = None # Default - Donor name conversion map


    # Resolve which one to use
    if args.samples and args.samples_deprecated:
        parser.error("Provide either --samples or positional samples, not both.")

    if args.samples_deprecated:
        warnings.warn(
            "Positional 'samples' is deprecated. Use --samples instead.",
            DeprecationWarning
        )
  

    # The swap correction and donor name files' columns are named in the annotations
    if args.common_annotations is None:
        for flag, val in (('--swap_correct', args.swap_correct),
                          ('--donorName_correct', args.donName_conv_df)):
            if val is not None:
                parser.error(f"{flag} needs --common_annotations, which names its columns")

    # If arguments -p (picard_dir) and -d (demultiplex_dir) is not provided
    # then pc_rs and pc_gc; dem_info are implied to be absent
    # i.e. without a picard output dir there can't be outputs for
    # CollectRnaSeqMetrics and CollectGcBiasMetrics similarly for demultiplexing
    dir_depend_args = {
        'picard_dir': ['pc_gc', 'pc_rs'],
        'demul_dir': ['dem_info'],
    }

    # Validate the optional parameters, if present
    opt_file_params = {
        'ss_l': ['.out', 'REG'], 'pc_gc': ['.txt', 'GC'], 
        'pc_rs':['.txt', 'RNASEQMETRIC'], 
        'ss_g_f': ['.stats', 'GENE_FEATURE'], 
        'ss_gf_f': ['.stats', 'GENEFULL_FEATURE'],
        'ss_g_s': ['.csv', 'GENE_SUMM'], 
        'ss_gf_s': ['.csv', 'GENEFULL_SUMM'], 
        'ss_bc': ['.stats', 'BARCODE_STATS'], 
        'dem_info': ['.tsv', 'DEMUX'], 
        'cr_summ': ['.csv', 'CR_SUMMARY'],
        'output_file': ['.tsv', None],
        'map_file': ['.tsv', None]
    }

    # List of programs from which no stats need be recorded
    exclude_progs=[]

    # Extension test for files and dir exists for directories (only for BAM)
    # If these parameters are present, they should have appropriate extensions
    for k, v in vars(args).items():
        if k == 'demul_dir':
            continue
        if k in opt_file_params and v != None and not v.endswith(opt_file_params[k][0]):
            raise ValueError(f"The file extension in {v} for the parameter {k} is unexpected!")
        elif k == 'bam_dir' and ( v == None or not os.path.isdir(v)):
            raise ValueError(f"The directory {v} provided for the parameter {k} doesn't exist!")
        elif k.endswith('dir') and ( v == None or not os.path.isdir(v)):
            print(f"No directory was provided for the parameter {k}! Hence, will remove corresponding\n"
                  " outputs.")
            for p in dir_depend_args[k]:
                exclude_progs.append(opt_file_params[p][1])
        elif k in opt_file_params and v == None and not k.endswith('dir') and not k.endswith('file'):
            exclude_progs.append(opt_file_params[k][1])
        else:
            continue


    out=args.output_file
    map_names = pd.read_csv(args.map_file, delimiter="\t", names=["val_in_log", "curr_val", "prog", "sub_prog", "desc"])

    # A cellranger map's own columns come from cellranger's summary.csv:
    # read it even without --cr_summ (else every pool has no file to read)
    cr_cols = map_names[(map_names["prog"] == "CELLRANGER")
                        & ~map_names["sub_prog"].str.contains("DEMUX")]
    if args.cr_summ is None and not cr_cols.empty:
        args.cr_summ = "summary.csv"
        exclude_progs = [p for p in exclude_progs if p != "CR_SUMMARY"]
        print(f"{args.map_file} has cellranger's columns: reading each pool's "
              f"{args.cr_summ} (--cr_summ)")

    # If file doesn't exist create one else open as pandas dataframe
    try:
        combo_log = pd.read_csv(out, sep = "\t", header=[0, 1, 2])

        # DON'T SUPPORT CATCHING OLDER FILES

    except Exception as e:
        # Catch any other potential exceptions
        print(f"Will create a new file: {out}")

    # Annotations (optional): extra columns and the demultiplex versions
    data = {"columns": []}
    demul_dirs = {}
    if args.common_annotations is not None:

        # Load the user config
        with open(args.common_annotations) as f:
            data = json.load(f)

        with open(ANNOT_SCHEMA) as f:
            schema = json.load(f)
        validator = Draft202012Validator(schema)
        errors = sorted(validator.iter_errors(data), key=lambda e: list(e.path))
        if errors:
            parser.error(
                f"{args.common_annotations} doesn't match {ANNOT_SCHEMA}:\n"
                + "\n".join(f"  {'/'.join(map(str, e.path))}: {e.message}" for e in errors)
            )

        # Wet Lab file, Filter wet lab file's columns, if needed
        if has_wet_lab_value_column(data):
            if args.wet_lab_file is None:
                parser.error(
                    f"The columns of {args.common_annotations} look up the wet lab file "
                    "('wet_lab.' columns): give it with --wet_lab_file"
                )
            df = auto_read(args.wet_lab_file)

        demul_dirs = get_demux_paths(data, info=True)

    # Get all columns for the output df; the pool name always comes first
    extra_cols = [ col["columnInLogs"] for col in data["columns"] if "columnInLogs" in col]
    if list(SAMPLE_COL) not in extra_cols:
        extra_cols.insert(0, list(SAMPLE_COL))
    cols_list = get_all_columns(map_names, extra_cols)

    for flag, val, key in (('--swap_correct', args.swap_correct, 'swap_correction_df'),
                           ('--donorName_correct', args.donName_conv_df, 'individualID_conv_df')):
        if val is not None and key not in data:
            parser.error(f"{flag} needs '{key}' in {args.common_annotations}, which names its columns")

    if args.swap_correct is not None:
        swap_corr_df = auto_read(args.swap_correct)
        pool_name = data['swap_correction_df']['pool_column']
        don_name_from = data['swap_correction_df']['donor_from']
        don_name_to = data['swap_correction_df']['donor_to']
        donor_map = swap_corr_df.set_index([pool_name, don_name_from])[don_name_to].to_dict()

    if args.donName_conv_df is not None:
        donName_conv_df = auto_read(args.donName_conv_df)
        donName_conv_from = data["individualID_conv_df"]["from_donorName"]
        donName_conv_to = data["individualID_conv_df"]["to_donorName"]
        donName_map = dict(zip(donName_conv_df[donName_conv_from], donName_conv_df[donName_conv_to]))


    # Process each sample -----------------------------------------------------------------------------------------------------------------------------------------------
    # List containing per sample values as lists (list of lists)
    row_list = []
    for sample in samples:
        skip_sample = False # By default, don't skip any sample
        # NEW STYLE ANNOTIONS
        # PROCESS THE DATA
        processed_data = process_columns(data, sample, df).by_logs
        processed_data.setdefault(SAMPLE_COL, sample)

        # create per sample copy of exclude_prog list
        samp_excl_progs = exclude_progs.copy()

        # Parse file structures for bam files, picard files and demultiplex info files
        bam_st = args.bam_struct.replace("<sample>", sample)
        pc_st = args.pc_struct.replace("<sample>", sample) if args.pc_struct is not None else ""
        dem_st = args.dem_struct.replace("<sample>", sample) if args.dem_struct is not None else ""

        samp_dem_dir = dem_dir
        # Each pool's demultiplex dir comes from its version in the swap
        # correction file, when given; else from --demul_dir
        if swap_corr_df is not None:
            samp_dem_dir = final_demultiplex_version(data['swap_correction_df'], 
                swap_df=swap_corr_df, pool_name=sample, 
                demux_paths=demul_dirs, logger=logger
            )
        
        # Get full filenames if user requires them to be tabulated
        ss_log_final = get_filename(bam_dir, bam_st, sample, args.ss_l)
        ss_gene_summary = get_filename(bam_dir, bam_st, sample, args.ss_g_s)
        ss_genefull_summary = get_filename(bam_dir, bam_st, sample, args.ss_gf_s)
        ss_gene_features = get_filename(bam_dir, bam_st, sample, args.ss_g_f)
        ss_genefull_features = get_filename(bam_dir, bam_st, sample, args.ss_gf_f)
        ss_bc_stats = get_filename(bam_dir, bam_st, sample, args.ss_bc)
        cr_summary = get_filename(bam_dir, bam_st, sample, args.cr_summ, new_demux=True)
        # cellranger writes it in a folder named by the pool ('<sample>/')
        if not cr_summary and not bam_st.endswith("/"):
            cr_summary = get_filename(bam_dir, bam_st + "/", sample, args.cr_summ, new_demux=True)
        pc_gc_file = get_filename(pic_dir, pc_st, sample, args.pc_gc)
        pc_rs_file = get_filename(pic_dir, pc_st, sample, args.pc_rs)
        dem_file = get_filename(samp_dem_dir, dem_st, sample, args.dem_info, new_demux=True) # For older formats, use False


        # Test if at least one of the input files exists
        all_files = [
            ss_log_final, ss_gene_summary,
            ss_genefull_summary, ss_gene_features,
            ss_genefull_features, ss_bc_stats, cr_summary,
            pc_gc_file, pc_rs_file, dem_file
        ]
        files_dict = {
            "STAR_final": ss_log_final, "PICARD_GC": pc_gc_file, 
            "PICARD_RNASeq": pc_rs_file, "Gene_Features": ss_gene_features, 
            "GeneFull_Features": ss_genefull_features, "Gene_Summary": ss_gene_summary, 
            "GeneFull_Summary": ss_genefull_summary, "Barcodes_stats": ss_bc_stats, 
            "CR_summary": cr_summary,
            "Demultiplex_stats": dem_file,
            # FUTURE
            # "Basic_Demultiplex_stats": dem_file_basic,
            # "Hashsolo_Demultiplex_stats": dem_file_hashsolo,
            # "Vireo_Demultiplex_stats": dem_file,
        }

        # Check for each sample in the list if it has all 
        # required files otherwise mark as "" for the respective sample (i.e. update samp_excl_progs list)
        per_samp_check = {
            'REG': ss_log_final, 'GC': pc_gc_file, 
            'RNASEQMETRIC': pc_rs_file, 'GENE_FEATURE': ss_gene_features, 
            'GENEFULL_FEATURE': ss_genefull_features, 
            'GENE_SUMM': ss_gene_summary, 'GENEFULL_SUMM': ss_genefull_summary, 
            'BARCODE_STATS': ss_bc_stats, 'DEMUX': dem_file,
            'CR_SUMMARY': cr_summary,
        }
        
        for k, v in per_samp_check.items():
            if k not in samp_excl_progs and not v:
                samp_excl_progs.append(k)


        if set(per_samp_check) <= set(samp_excl_progs):
            skip_sample=True

        if skip_sample:
            # Where each requested output was looked for
            searched = [
                f"{suffix} in {loc}{st}"
                for loc, st, suffix in (
                    (bam_dir, bam_st, args.ss_l), (bam_dir, bam_st, args.ss_g_s),
                    (bam_dir, bam_st, args.ss_gf_s), (bam_dir, bam_st, args.ss_g_f),
                    (bam_dir, bam_st, args.ss_gf_f), (bam_dir, bam_st, args.ss_bc),
                    (bam_dir, bam_st, args.cr_summ), (pic_dir, pc_st, args.pc_gc),
                    (pic_dir, pc_st, args.pc_rs), (samp_dem_dir, dem_st, args.dem_info),
                ) if suffix is not None and loc
            ]
            warnings.warn(
                f"Skipping {sample}: none of the requested files were found "
                f"(looked for: {'; '.join(searched) or 'no output requested'})"
            )
            continue

        row_list.append(write_logs(
            cols_list.to_numpy(), map_names, 
            files_dict, samp_excl_progs, sample, 
            logger=logger, 
            processed_data=processed_data,
            )
        )
    
    # Nothing to add: don't write a table without rows
    if not row_list:
        sys.exit(
            "ERROR: no pool had any of the requested files, so nothing was "
            f"written to {out}. Check the warnings above for where each file "
            "was looked for (the pool names, --bam_dir and --bam_struct, and "
            "the outputs requested, e.g. --cr_summ for cellranger)"
        )

    temp_df = pd.DataFrame(row_list, columns=pd.MultiIndex.from_frame(cols_list, names=["prog", "sub_prog", "curr_val"]))
    try:
        combo_log = pd.concat([combo_log.astype(temp_df.dtypes), temp_df.astype(combo_log.dtypes)], ignore_index=True, sort=False)
    except:
        combo_log = temp_df
    # resolve duplicates (keep latest)
    combo_log = combo_log.drop_duplicates(keep="last")

    # Demultiplexing tools of the map (STARsolo's or cellranger's, one per
    # modality for multiome); older map files (e.g. Final_out_MAP_2.tsv)
    # have no vireo columns
    demux_tools = demux_tool_columns(combo_log.columns)

    # --- Convert columns to numeric ---
    for prog, basic, mode, tag in demux_tools:
        for col in [(prog, basic, "N_CELLS_START"),
                    (prog, basic, "N_CELLS_LOW_MITO_PERCENT"),
                    (prog, mode, f"N_DOUBLET_CELLS_{tag}"),
                    (prog, mode, f"N_NEGATIVE_CELLS_{tag}")]:
            if col in combo_log.columns:
                combo_log[col] = pd.to_numeric(combo_log[col], errors="coerce")

    # STARsolo's run time, when the map file has its column
    if ("STAR", "REG", "RUN_TIME") in combo_log.columns:
        combo_log[("STAR", "REG", "RUN_TIME")] = star_run_time(
            combo_log[("STAR", "REG", "JOB_START")],
            combo_log[("STAR", "REG", "JOB_FINISH")],
        )

    # If the demux file is not used for compilation then skip these steps
    if args.dem_info != None:
        for prog, basic, mode, tag in demux_tools:
            try:
                base = combo_log[(prog, basic, "N_CELLS_START")]
                mito = combo_log[(prog, basic, "N_CELLS_LOW_MITO_PERCENT")]
                doublets = combo_log[(prog, mode, f"N_DOUBLET_CELLS_{tag}")]
                negatives = combo_log[(prog, mode, f"N_NEGATIVE_CELLS_{tag}")]

                # Ratios
                combo_log[(prog, mode, "DOUBLET_PCT")] = doublets.divide(base)
                combo_log[(prog, mode, "NEGATIVE_PCT")] = negatives.divide(base)

                # Derived counts
                demuxed = mito.subtract(doublets).subtract(negatives)
                combo_log[(prog, mode, "N_DEMUXED_CELLS")] = demuxed

                # Retention
                combo_log[(prog, mode, "CELL_RENTENTION")] = demuxed.divide(base)

            except Exception as e:
                print(f"Error processing {prog} {mode}: {e}")

    # OLD STYLE
    # # Swap correction based on mapping file
    # if swap_corr_df is not None and not swap_corr_df.empty:

    #     def rename_donors(row):
    #         import re
    #         pattern = re.compile(r"([^:,]+)\s*:\s*(\d+)")

    #         def replace(match):
    #             donor = match.group(1).strip()
    #             count = match.group(2)

    #             new_donor = donor_map.get((row[("LAB", "SAMPLE", "SAMPLE")], donor), donor)

    #             # Drop donor if mapping exists but is NaN
    #             if pd.isna(new_donor):
    #                 return ""
    #             elif donName_conv_df is not None and not donName_conv_df.empty and new_donor in donName_map:
    #                 new_donor = donName_map.get(new_donor, new_donor)

    #             return f"{new_donor}: {count}"

    #         return pattern.sub(replace, row[("STARsolo", "DEMUX_VS", "N_CELLS_AFTER_DEMUX_VS")])

    #     combo_log[("STARsolo", "DEMUX_VS", "N_CELLS_AFTER_DEMUX_VS")] = combo_log.apply(rename_donors, axis=1)
    #     # Clean up separators left behind by dropped donors
    #     combo_log[("STARsolo", "DEMUX_VS", "N_CELLS_AFTER_DEMUX_VS")] = (
    #         combo_log[("STARsolo", "DEMUX_VS", "N_CELLS_AFTER_DEMUX_VS")]
    #         .str.replace(r"[:,\s]*,", ",", regex=True)
    #         .str.strip(" ,")
    #         )

    # Donors of vireo's counts (each modality's, for multiome)
    for col in [c for c in combo_log.columns if c[2] == "N_CELLS_AFTER_DEMUX_VS"]:
        combo_log = apply_donor_renaming(
            combo_log, swap_corr_df, donor_map, donName_map, col, SAMPLE_COL
        )

    combo_log.replace([np.inf, -np.inf], np.nan, inplace=True)
    combo_log.to_csv(out, sep = "\t", index=False)
    

# Run this only when executed through Snakemake
if __name__ == "__main__":
    main()
