"""Render an ABI .ab1 trace as a multi-page electropherogram PDF.

Usage: python electropherogram.py input.ab1 output.pdf
"""
import sys
from datetime import datetime
from pathlib import Path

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


def run_time(abif, date_key, time_key):
    try:
        stamp = datetime.strptime(f'{abif[date_key]} {abif[time_key]}', '%Y-%m-%d %H:%M:%S')
    except (KeyError, ValueError):
        return ''
    return stamp.strftime('%b %d, %Y %I:%M %p')


def render(ab1_path, pdf_path):
    record = SeqIO.read(ab1_path, 'abi')
    abif = record.annotations['abif_raw']
    calls = text(abif, 'PBAS2') or str(record.seq)
    quality = np.array(record.letter_annotations['phred_quality'])
    peaks = np.array(abif['PLOC2'])
    order = text(abif, 'FWO_1')
    traces = {base: np.array(abif[f'DATA{9 + i}'], dtype=float) for i, base in enumerate(order)}

    start = int(abif.get('ASPt2', abif.get('ASPt1', 0)))
    end = int(abif.get('AEPt2', abif.get('AEPt1', len(traces['A']))))
    first_peak = int(abif.get('B1Pt2', abif.get('B1Pt1', start)))

    # One y scale for the whole document, set by the tall peaks in the called region
    called_heights = np.array([max(traces[b][p] for b in 'ACGT') for p in peaks])
    y_max = float(np.percentile(called_heights, 98)) if len(called_heights) else 1000.0
    y_max = max(100.0, round(y_max))

    signal = dict(zip(order, abif.get('S/N%1', (0, 0, 0, 0))))
    hisqv = int(np.sum(quality >= 20))
    header = {
        'left': [
            f"S/N  G:{signal.get('G', 0)}  A:{signal.get('A', 0)}  T:{signal.get('T', 0)}  C:{signal.get('C', 0)}",
            text(abif, 'SPAC2'),
            f"{text(abif, 'SVER2')}     Cap:{abif.get('LANE1', '')}",
        ],
        'center': [
            Path(ab1_path).stem,
            text(abif, 'SMPL1'),
            text(abif, 'PDMF2') or text(abif, 'PDMF1'),
            f'Pts {start} to {end}  Pk1 Loc:{first_peak}',
            f"Version {text(abif, 'SVER1')}    HiSQV Bases: {hisqv}",
        ],
        'right': [
            f"Inst Model/Name {text(abif, 'HCFG3') or text(abif, 'MODL1')}/{text(abif, 'MCHN1')}",
            run_time(abif, 'RUND3', 'RUNT3'),
            run_time(abif, 'RUND4', 'RUNT4'),
            f"Spacing:{float(abif.get('SPAC1', 0)):.2f}  Pts/Panel {SCANS_PER_PANEL}",
            f"Plate Name: {text(abif, 'CTNM1')}",
        ],
    }

    # Processed traces (DATA9-12) and PLOC2 are indexed from the analysis start, so panels run from 0
    panel_starts = list(range(0, len(traces['A']), SCANS_PER_PANEL))
    pages = [panel_starts[i:i + PANELS_PER_PAGE] for i in range(0, len(panel_starts), PANELS_PER_PAGE)]
    printed = datetime.now().strftime('%a %b %d, %Y %I:%M %p')

    with PdfPages(pdf_path) as pdf:
        for page_number, page in enumerate(pages, start=1):
            fig = plt.figure(figsize=(11, 8.5))
            for column, x, align in (('left', 0.03, 'left'), ('center', 0.5, 'center'), ('right', 0.97, 'right')):
                for row, line in enumerate(header[column]):
                    fig.text(x, 0.975 - row * 0.016, line, ha=align, va='top', fontsize=7.5)

            top, bottom = 0.885, 0.05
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

            fig.text(0.03, 0.02, f'Printed on: {printed}', fontsize=7.5)
            fig.text(0.97, 0.02, f'Electropherogram Data   Page {page_number} of {len(pages)}',
                     ha='right', fontsize=7.5)
            pdf.savefig(fig)
            plt.close(fig)
    return len(pages), y_max, hisqv


if __name__ == '__main__':
    print(render(sys.argv[1], sys.argv[2]))
