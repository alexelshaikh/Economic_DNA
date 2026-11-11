"""Figure 2 presentation and numerical annotation locations; no model defaults."""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import LogLocator, NullFormatter, MaxNLocator
from scipy.optimize import brentq


def plot_unit_costs(frame, annual_declines, scenario, *, panel, palette):
    """Draw unchanged 2026--2100 curves, with readable crossing details.

    Panel c's inset explicitly extends the anchored scenarios backward. It must
    never be presented as an observed historical crossing or a future crossing.
    """
    write = panel == 'a'
    allocated = panel == 'c'
    anchor = scenario.dna_synthesis_cost_per_mb if write else scenario.dna_sequencing_cost_per_mb
    years = frame.year.to_numpy()
    cloud_anchor = float(frame.Amazon.iloc[0]) / (1-scenario.amazon_decline_percent/100)**(years[0]-scenario.amazon_price_base_year)
    coefficients = -np.log1p(-np.asarray(annual_declines)/100)
    cloud_coefficient = -np.log1p(-scenario.amazon_decline_percent/100)
    markers = ['o', '^', '*', 'd', 'x'] if write else ['o', '*', 'd', 'x']
    colors = [palette[1], palette[3], palette[0], palette[0], palette[0]] if write else [palette[1], palette[0], palette[0], palette[0]]
    if len(coefficients) != len(markers):
        raise ValueError('Revisit Figure 2 annotation styling if the scenario list changes.')

    def dna_cost(year, coefficient):
        return anchor*np.exp(-coefficient*(np.asarray(year)-scenario.dna_cost_base_year))

    def cloud_cost(year):
        return cloud_anchor*np.exp(-cloud_coefficient*(np.asarray(year)-scenario.amazon_price_base_year))

    crossings = []
    for coefficient, decline in zip(coefficients, annual_declines):
        def difference(year):
            return np.log(anchor)-coefficient*(year-scenario.dna_cost_base_year) - (np.log(cloud_anchor)-cloud_coefficient*(year-scenario.amazon_price_base_year))
        if difference(2000)*difference(2100) <= 0:
            year = brentq(difference, 2000, 2100, xtol=1e-11)
            if allocated or year >= years[0]:
                crossings.append({'coefficient': coefficient, 'annual_decline_percent': decline,
                                  'parity_year': year, 'cost_usd_per_mb': float(cloud_cost(year)),
                                  'is_backward_extension': bool(year < years[0])})
    crossings = pd.DataFrame(crossings)
    fig = plt.figure(figsize=(10.8, 4.15))
    ax = fig.add_axes([.085, .17, .695, .70])
    for index, (column, decline, color, marker) in enumerate(zip(frame.columns[2:], annual_declines, colors, markers)):
        qualifier = ' (fit)' if index == 0 else '\n(matches sequencing)' if write and index == 1 else ''
        ax.plot(years, frame[column], color=color, marker=marker, markevery=8, markersize=4.5,
                lw=1.6, ls='-' if index == 0 else '--', label=f'DNA {decline:.2f}%{qualifier}')
    cloud_name = 'upload' if write else 'retrieval +\nallocated storage' if allocated else 'retrieval'
    ax.plot(years, frame.Amazon, color=palette[2], lw=1.8,
            label=f'Amazon {cloud_name}\n{scenario.amazon_decline_percent:g}%')
    ax.set_yscale('log')
    ax.set_xlim(years[0]-2, years[-1]+2)
    ax.set_xticks([2026, 2050, 2075, 2100])
    ax.set_xlabel('Calendar year', fontsize=12, labelpad=5)
    ax.set_ylabel('USD per retrieved MB' if allocated else 'USD per logical MB', fontsize=12)
    title = {'a':'Writing: DNA synthesis vs Amazon upload',
             'b':'Reading: DNA sequencing vs Amazon retrieval',
             'c':'DNA sequencing vs Amazon retrieval + allocated storage'}[panel]
    ax.set_title(title, loc='left', fontsize=13.5, fontweight='bold', pad=9)
    ax.tick_params(which='major', labelsize=10.5, length=3, pad=4)
    ax.tick_params(which='minor', length=0)
    ax.grid(False, which='both')
    ax.legend(loc='upper left', bbox_to_anchor=(1.015, 1.02), title='Annual cost decline',
              fontsize=10.3, title_fontsize=10.5, frameon=True, borderpad=.6,
              handlelength=2, labelspacing=.8, borderaxespad=0)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_linewidth(.8)
        spine.set_color('.25')
    # Retain the endpoint gap semantics without text over the intersection cluster.
    baseline = frame.iloc[:, 2].to_numpy()
    for index in ((0, len(years)-1) if write else ()):
        low, high = sorted((baseline[index], frame.Amazon.iloc[index]))
        ax.vlines(years[index], low, high, color='.35', ls=':', lw=.9)
        ax.hlines([low, high], years[index]-.45, years[index]+.45, color='.35', lw=1)
        orders = abs(np.log10(high/low))
        ax.annotate(rf'$\times 10^{{{round(orders)}}}$', (years[index], np.sqrt(low*high)),
                    xytext=(5 if index == 0 else -5, 0), textcoords='offset points',
                    ha='left' if index == 0 else 'right', va='center', fontsize=10)
    note = ('Synthesis fit: no crossing by 2100.' if write else
            'Only sequencing is priced for DNA.' if not allocated else
            'Storage allocated at 1% retrieval/year; DNA sequencing is below this comparator from 2026.')
    fig.text(.085, .025, note, fontsize=10, color='.25')

    # Wide inset + an external legend keep annotations clear at manuscript scale.
    zoom = ax.inset_axes([.20, .12, .68, .53], zorder=7)
    ordered = crossings.sort_values('parity_year')
    left, right = ordered.parity_year.min(), ordered.parity_year.max()
    padding = max(.65, (right-left)*.12)
    detail_years = np.linspace(left-padding, right+padding, 700)
    for index, (coefficient, color, marker) in enumerate(zip(coefficients, colors, markers)):
        zoom.plot(detail_years, dna_cost(detail_years, coefficient), color=color,
                  ls='-' if index == 0 else '--', lw=1.5)
    zoom.plot(detail_years, cloud_cost(detail_years), color=palette[2], lw=1.8)
    zoom.set_yscale('log')
    zoom.set_xlim(detail_years[0], detail_years[-1])
    zoom.set_ylim(ordered.cost_usd_per_mb.min()/4, ordered.cost_usd_per_mb.max()*5)
    zoom.set_title('Crossing years: backward extension of 2026 scenarios' if allocated else 'Crossing years (unit-cost parity)',
                   fontsize=10, fontweight='semibold', pad=5,
                   bbox={'facecolor':'white', 'edgecolor':'none', 'pad':1.5})
    zoom.set_ylabel('USD/MB', fontsize=9.5, labelpad=3)
    zoom.tick_params(which='major', labelsize=9.5, pad=2, length=2)
    zoom.tick_params(which='minor', length=0)
    zoom.yaxis.set_major_locator(LogLocator(base=10, numticks=3))
    zoom.yaxis.set_minor_formatter(NullFormatter())
    zoom.xaxis.set_major_locator(MaxNLocator(4, integer=True))
    zoom.grid(False, which='both')
    for spine in zoom.spines.values():
        spine.set_visible(True)
        spine.set_color('.3')
        spine.set_linewidth(.9)
    label_positions = [(.11, .85), (.36, .12), (.63, .82), (.88, .15)]
    for row, position in zip(ordered.itertuples(), label_positions):
        zoom.plot(row.parity_year, row.cost_usd_per_mb, 'o', ms=5.5, mfc='white', mec='.15', mew=1, zorder=8)
        # Round only the label; the point and exported crossing retain precision.
        zoom.annotate(f'{row.parity_year:.0f}', (row.parity_year, row.cost_usd_per_mb),
                      xytext=position, textcoords='axes fraction', ha='center', va='center',
                      fontsize=10, fontweight='semibold', color='.12', zorder=9,
                      bbox={'facecolor':'white', 'edgecolor':'none', 'pad':1.2},
                      arrowprops={'arrowstyle':'->', 'lw':1, 'color':'.15', 'shrinkA':3, 'shrinkB':4})
        if not row.is_backward_extension:
            ax.plot(row.parity_year, row.cost_usd_per_mb, 'o', ms=4, mfc='white', mec='.15', mew=.8, zorder=5)
    if allocated:
        fig.text(.80, .24, 'Inset: mathematical\nbackward extension,\nnot observed prices.\nNo future crossing\nin this panel.', fontsize=9.7, color='.3', va='top')
    else:
        indicator = ax.indicate_inset_zoom(zoom, edgecolor='.45', linewidth=.8, alpha=.65)
        indicator.set_zorder(1)
    return fig, crossings
