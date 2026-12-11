"""Render an ABI .ab1 trace as a multi-page electropherogram PDF.

Usage: python electropherogram.py input.ab1 output.pdf
"""
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from Bio import SeqIO

COLORS = {'A': '#00a000', 'C': '#0000ff', 'G': '#000000', 'T': '#ff0000', 'N': '#888888'}
PANELS_PER_PAGE = 6
SCANS_PER_PANEL = 1300
LABEL_EVERY = 11


def text(abif, key, default=''):
    value = abif.get(key, default)
    return value.decode(errors='ignore').strip() if isinstance(value, bytes) else value


def render(ab1_path, pdf_path):
    record = SeqIO.read(ab1_path, 'abi')
    abif = record.annotations['abif_raw']
    calls = text(abif, 'PBAS2') or str(record.seq)
    peaks = np.array(abif['PLOC2'])
    order = text(abif, 'FWO_1')
    traces = {base: np.array(abif[f'DATA{9 + i}'], dtype=float) for i, base in enumerate(order)}


    # One y scale for the whole document, set by the tall peaks in the called region
    called_heights = np.array([max(traces[b][p] for b in 'ACGT') for p in peaks])
    y_max = float(np.percentile(called_heights, 98)) if len(called_heights) else 1000.0
    y_max = max(100.0, round(y_max))

    # Processed traces (DATA9-12) and PLOC2 are indexed from the analysis start, so panels run from 0
    panel_starts = list(range(0, len(traces['A']), SCANS_PER_PANEL))
    pages = [panel_starts[i:i + PANELS_PER_PAGE] for i in range(0, len(panel_starts), PANELS_PER_PAGE)]

    with PdfPages(pdf_path) as pdf:
        for page in pages:
            fig = plt.figure(figsize=(11, 8.5))
            top, bottom = 0.92, 0.05
            height = (top - bottom) / PANELS_PER_PAGE
            for slot, x0 in enumerate(page):
                x1 = x0 + SCANS_PER_PANEL
                ax = fig.add_axes([0.06, top - (slot + 1) * height + 0.004, 0.92, height * 0.68])
                xs = np.arange(x0, min(x1, len(traces['A'])))
                for base in 'GATC':
                    ax.plot(xs, traces[base][xs], color=COLORS[base], lw=0.7)
                ax.set_xlim(x0, x1)
                ax.set_ylim(0, y_max)
                ax.set_yticks([0, y_max // 2, y_max])
                ax.tick_params(axis='y', labelsize=7, length=0)
                ax.set_xticks([])
                for side in ('top', 'right'):
                    ax.spines[side].set_visible(False)

                # Base calls and position numbers above the panel
                in_panel = np.where((peaks >= x0) & (peaks < x1))[0]
                for i in in_panel:
                    base = calls[i] if calls[i] in COLORS else 'N'
                    ax.text(peaks[i], y_max * 1.27, base, color=COLORS[base], ha='center', va='bottom',
                            fontsize=6.5, family='monospace', clip_on=False)
                    if i % LABEL_EVERY == 0:
                        ax.text(peaks[i], y_max * 1.04, str(i + 1), ha='center', va='bottom',
                                fontsize=6.5, clip_on=False)
            pdf.savefig(fig)
            plt.close(fig)
    return len(pages), y_max


if __name__ == '__main__':
    print(render(sys.argv[1], sys.argv[2]))
