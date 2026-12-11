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

COLORS = {'A': '#00a000', 'C': '#0000ff', 'G': '#000000', 'T': '#ff0000'}
PANELS_PER_PAGE = 6
SCANS_PER_PANEL = 1300


def render(ab1_path, pdf_path):
    record = SeqIO.read(ab1_path, 'abi')
    abif = record.annotations['abif_raw']
    order = abif['FWO_1'].decode()
    traces = {base: np.array(abif[f'DATA{9 + i}'], dtype=float) for i, base in enumerate(order)}

    start = int(abif.get('ASPt2', abif.get('ASPt1', 0)))
    y_max = max(trace.max() for trace in traces.values())

    panel_starts = list(range(start, len(traces['A']), SCANS_PER_PANEL))
    pages = [panel_starts[i:i + PANELS_PER_PAGE] for i in range(0, len(panel_starts), PANELS_PER_PAGE)]

    with PdfPages(pdf_path) as pdf:
        for page in pages:
            fig = plt.figure(figsize=(11, 8.5))
            top, bottom = 0.95, 0.05
            height = (top - bottom) / PANELS_PER_PAGE
            for slot, x0 in enumerate(page):
                x1 = x0 + SCANS_PER_PANEL
                ax = fig.add_axes([0.06, top - (slot + 1) * height + 0.004, 0.92, height * 0.85])
                xs = np.arange(x0, min(x1, len(traces['A'])))
                for base in 'GATC':
                    ax.plot(xs, traces[base][xs], color=COLORS[base], lw=0.7)
                ax.set_xlim(x0, x1)
                ax.set_ylim(0, y_max)
                ax.tick_params(axis='y', labelsize=7, length=0)
                ax.set_xticks([])
                for side in ('top', 'right'):
                    ax.spines[side].set_visible(False)
            pdf.savefig(fig)
            plt.close(fig)
    return len(pages)


if __name__ == '__main__':
    print(render(sys.argv[1], sys.argv[2]))
