import argparse
import sys

import pandas as pd
from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord

REQUIRED_COLUMNS = ("SampleID", "Amplicon", "Forward", "Reverse")


def read_adapter_csv(filename):
    """Read the adapter CSV; exit with a clear message if it can't be used (#26)."""
    try:
        df = pd.read_csv(filename, dtype=str)
    except pd.errors.EmptyDataError:
        sys.exit(f"Adapter CSV {filename} is empty; expected columns {', '.join(REQUIRED_COLUMNS)}")
    missing = [col for col in REQUIRED_COLUMNS if col not in df.columns]
    if missing:
        sys.exit(
            f"Adapter CSV {filename} is missing column(s) {', '.join(missing)}; "
            f"expected {', '.join(REQUIRED_COLUMNS)}"
        )
    if df.empty:
        sys.exit(f"Adapter CSV {filename} has no adapter rows")
    for col in REQUIRED_COLUMNS:
        blank = df[col].isna() | (df[col].str.strip() == "")
        if blank.any():
            rows = ", ".join(str(i + 2) for i in df.index[blank])  # +2: header line, 1-based
            sys.exit(f"Adapter CSV {filename} has an empty {col} on line(s) {rows}")
    return df


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Create anchored linked adapter FASTA from a CSV file."
    )
    parser.add_argument("filename", help="CSV file with adapter definitions")
    parser.add_argument("-o", "--output", required=True, help="Output adapter FASTA file")
    args = parser.parse_args(argv)

    df = read_adapter_csv(args.filename)

    df['SampleIDamplicon'] = df['SampleID'].str.cat(df['Amplicon'], sep="_")
    df['SampleIDamplicon'] = df['SampleIDamplicon'].astype(str) + ";"

    df['Forward'] = df['Forward'].str.replace('I', 'N')
    df['Reverse'] = df['Reverse'].str.replace('I', 'N')

    df['ReverseRC'] = [str(Seq(x).reverse_complement()) for x in df['Reverse']]

    df['LinkedAdapters'] = df['Forward'].str.cat(df['ReverseRC'], sep="...")
    df['LinkedAdapters'] = df['LinkedAdapters'].map('^{}$'.format)

    records = [
        SeqRecord(Seq(adapter), id=name, description="")
        for name, adapter in zip(df['SampleIDamplicon'], df['LinkedAdapters'])
    ]
    with open(args.output, 'w') as f_out:
        SeqIO.write(records, f_out, 'fasta')


if __name__ == "__main__":
    main()
