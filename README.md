# nycu-lifescilab-electropherogram

Render ABI Sanger sequencing traces (`.ab1`) as printable, multi-page electropherogram PDFs, similar in layout to the reports produced by sequencing core facilities.

Each page has six panels of 1300 scans. Every panel shows the four processed dye traces (A green, C blue, G black, T red), with the base calls above it and a position number every 11 bases. A header carries the run metadata stored in the file: sample name, signal-to-noise per dye, basecaller and mobility file, analysed scan range, instrument, run times, plate name and the number of high-quality (QV ≥ 20) bases.

## Requirements

- Python 3.8+
- [Biopython](https://biopython.org/)
- matplotlib
- NumPy

```sh
pip install biopython matplotlib numpy
```

## Usage

```sh
python electropherogram.py sample.ab1 sample_electropherogram.pdf
```

The script prints `(pages, y_max, hisqv)`: the number of pages written, the y-axis maximum used for every panel, and the count of bases with quality 20 or higher.

To convert a whole folder of traces:

```sh
for f in *.ab1; do
    python electropherogram.py "$f" "${f%.ab1}_electropherogram.pdf"
done
```

## Notes

- The y-axis is shared by all panels and set to the 98th percentile of the called peak heights, so a few very tall peaks do not flatten the rest of the trace.
- Base calls come from the edited sequence (`PBAS2`) when it is present.
- Panels are drawn from the processed traces (`DATA9`–`DATA12`), whose scan numbers already start at the analysis start point.

## License

This project is licensed under the GNU General Public License v3.0. See [LICENSE](LICENSE).
