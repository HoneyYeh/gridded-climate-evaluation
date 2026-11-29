"""Publication figures (PNG at the configured dpi and vector PDF)."""
from __future__ import annotations

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from matplotlib.font_manager import FontProperties
from matplotlib.lines import Line2D
from matplotlib.patches import FancyBboxPatch
from matplotlib.transforms import Bbox
import numpy as np
import pandas as pd

from .etccdi import ALL_INDICES, INDEX_GROUPS
from .io import Study
from .trends import MONTHS

TEMP = ("Tmax", "Tmin")   # variables drawn on the same scale so that they can be compared


def _group(var):
    return list(TEMP) if var in TEMP else [var]


def _year_axis(ax, step=4):
    ax.xaxis.set_major_locator(mdates.YearLocator(step))
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    for t in ax.get_xticklabels():
        t.set_rotation(45); t.set_ha("right")

# Product palette based on Okabe–Ito, with a darker orange for CERRA.
COLORS = {"Obs": "#000000", "MSWEP": "#0072B2", "CHIRPS": "#E69F00", "ERA5": "#009E73",
          "ERA5-Land": "#CC79A7", "CHIRTS": "#D55E00", "CERRA": "#9C3B00"}
MARKERS = {"Obs": "o", "MSWEP": "s", "CHIRPS": "^", "ERA5": "D", "ERA5-Land": "v", "CHIRTS": "P", "CERRA": "^"}
VAR_LABEL = {"PCP": "Precipitation", "Tmax": "Maximum temperature", "Tmin": "Minimum temperature"}


def _style(study: Study):
    f = study.cfg["figures"]
    plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": f["font_family"], "font.size": f["font_size"],
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5, "legend.frameon": False,
                         "axes.spines.top": False, "axes.spines.right": False, "pdf.fonttype": 42, "savefig.bbox": "tight"})
    sources = list(dict.fromkeys(source for variable in study.data for source in study.datasets(variable)))
    palette = plt.get_cmap("tab20")
    shapes = ("s", "^", "D", "v", "P", "X", "<", ">", "H", "d")
    for i, source in enumerate(sources):
        COLORS.setdefault(source, palette(i % palette.N))
        MARKERS.setdefault(source, shapes[i % len(shapes)])


def _mm(x):
    return x / 25.4


def _wide_stations(study):
    return study.cfg["figures"].get("station_layout") == "wide"


def _omit_uninformative(study):
    return study.cfg["figures"].get("omit_uninformative_panels", False)


def _centered_cells(count, columns):
    rows = (count + columns - 1) // columns
    cells_per_row, extra = divmod(count, rows)
    for row in range(rows):
        count_in_row = cells_per_row + (row < extra)
        offset = columns - count_in_row
        for column in range(count_in_row):
            start = offset + 2 * column
            yield row, column, slice(start, start + 2)


def _station_label(study, station):
    return f"{study.code(station)}  {study.stations.loc[station, 'name']}"


def _source_handles(sources):
    return [Line2D([], [], color=COLORS[src], marker=MARKERS[src], markersize=5, linewidth=1.2,
                   markerfacecolor="white" if src == "Obs" else COLORS[src],
                   label="Observations" if src == "Obs" else src) for src in sources]


def _save(fig, study: Study, name: str, *, bbox_inches=None):
    d = study.out / "figures"
    d.mkdir(parents=True, exist_ok=True)
    fig.savefig(d / f"{name}.png", dpi=study.cfg["figures"]["dpi"], bbox_inches=bbox_inches)
    fig.savefig(d / f"{name}.pdf", bbox_inches=bbox_inches)
    plt.close(fig)


# ---------------------------------------------------------------- framework
def framework(study: Study):
    _style(study)
    fig, ax = plt.subplots(figsize=(_mm(174), _mm(78)))
    ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(0, 44)
    boxes = [
        (1, "Input", "Station records\nGridded products\nconfig.yaml", "#F2F2F2"),
        (21, "Step 0\nQuality control", "Coordinates\nTime axis and gaps\nMissing-value codes\nDuplicated columns\nPlausibility\nReporting bias", "#FFF2CC"),
        (41, "Step 1\nValidation", "Matched dates\nDaily and monthly\nMultiple metrics\nPaired intervals\nProduct ranks",
         "#F1E7DB" if _wide_stations(study) else "#DDEBF7"),
        (61, "Step 2\nExtremes", "Stations and region\nETCCDI indices\nCoverage and\naggregation\nsensitivity", "#E2EFDA"),
        (81, "Step 3\nTrends", "IPTA\nSeasonal Kendall\nSen's slope\nCalendar months", "#FCE4D6"),
    ]
    for x, title, body, col in boxes:
        ax.add_patch(FancyBboxPatch((x, 14), 17, 27, boxstyle="round,pad=0.4,rounding_size=1.2", fc=col, ec="#404040", lw=0.6))
        ax.text(x + 8.5, 39.5, title, ha="center", va="top", fontsize=7.5, fontweight="bold")
        ax.text(x + 8.5, 32.0, body, ha="center", va="top", fontsize=6.3, linespacing=1.3)
    for x in [18.5, 38.5, 58.5, 78.5]:
        ax.annotate("", xy=(x + 2.4, 27.5), xytext=(x, 27.5), arrowprops=dict(arrowstyle="-|>", lw=0.9, color="#404040", mutation_scale=9))
    ax.add_patch(FancyBboxPatch((21, 1.5), 77, 8, boxstyle="round,pad=0.4,rounding_size=1.2", fc="white", ec="#404040", lw=0.6, ls="--"))
    ax.text(59.5, 5.5, "Output: purpose-dependent dataset recommendation (mean conditions, extremes, trends)\n"
            "+ QC report, tables and figures, fully reproducible from config.yaml", ha="center", va="center", fontsize=6.8)
    for x in [29.5, 49.5, 69.5, 89.5]:
        ax.annotate("", xy=(x, 10.1), xytext=(x, 13.4), arrowprops=dict(arrowstyle="-|>", lw=0.6, color="#808080"))
    _save(fig, study, "fig01_framework")


# ---------------------------------------------------------------- ETCCDI
def _box(ax, p, v, color, rng):
    if len(v) == 1:
        ax.scatter(p, v[0], s=13, facecolor="white" if color == COLORS["Obs"] else color,
                   edgecolor=color, linewidth=0.65, zorder=3)
        return
    b = ax.boxplot(v, positions=[p], widths=0.55, patch_artist=True, showfliers=False,
                   medianprops=dict(color="black", lw=0.8), whiskerprops=dict(lw=0.6), capprops=dict(lw=0.6),
                   boxprops=dict(lw=0.6))
    b["boxes"][0].set_facecolor(color if color != "#000000" else "#BFBFBF"); b["boxes"][0].set_alpha(0.55)
    ax.scatter(p + rng.uniform(-0.12, 0.12, len(v)), v, s=3, color="#404040", zorder=3, lw=0)
    ax.scatter(p, np.mean(v), marker="s", s=8, facecolor="white", edgecolor="black", lw=0.6, zorder=4)


def _etccdi_panel(ax, sub: pd.DataFrame, datasets: list[str], rng, compact=True):
    """Observations and datasets; datasets that share the same common years with the observations
    are drawn next to one observation box on these years; a dataset with other common years gets
    its own observation box (separated by a dotted line)."""
    groups = []      # (years, [datasets])
    for ds in datasets:
        yrs = tuple(sub[["Obs", ds]].dropna().index) if ds in sub else ()
        if not yrs:
            continue
        for g in groups:
            if g[0] == yrs:
                g[1].append(ds); break
        else:
            groups.append((yrs, [ds]))
    groups.sort(key=lambda g: -len(g[0]))
    pos, ticks, labels = 1, [], []
    for i, (yrs, dss) in enumerate(groups):
        if i:
            ax.axvline(pos - 0.5, color="#808080", lw=0.5, ls=":")
        for src in ["Obs"] + dss:
            v = sub.loc[list(yrs), src].values
            _box(ax, pos, v, COLORS[src], rng)
            ticks.append(pos); labels.append(f"{src}\n(n = {len(v)})" if compact else f"{src} ({len(v)})"); pos += 1
    if not groups:
        ax.text(0.5, 0.5, "no common year", ha="center", va="center", fontsize=6, transform=ax.transAxes)
    ax.set_xlim(0.4, max(pos - 0.4, 2.6))
    ax.set_xticks(ticks, labels, fontsize=5.5)
    return len(ticks)


def _informative_products(years, products):
    """Find products with a paired annual value other than zero in either series."""
    return [product for product in products if product in years
            and np.any(years[["Obs", product]].dropna().to_numpy() != 0)]


def etccdi_annual(study: Study, obs_years: pd.DataFrame, best: dict, all_datasets: bool = False):
    """As in the paper: box plots of the annual values, observations against the selected dataset
    (all_datasets=False) or against every dataset (all_datasets=True), on common years."""
    _style(study)
    present = set(obs_years.index.get_level_values(0))
    variable_by_index = {idx: var for var, indices in INDEX_GROUPS.items() for idx in indices}
    groups = {"PCP": list(INDEX_GROUPS["PCP"]),
              "TEMP": list(INDEX_GROUPS["Tmax"]) + list(INDEX_GROUPS["Tmin"]) + ["DTR"]}
    rng = np.random.default_rng(0)
    drop = study.cfg["figures"].get("etccdi_not_shown", [])
    omit_empty = _omit_uninformative(study)
    for g, idx in groups.items():
        panels = {}
        used_alternates = False
        for k in idx:
            if k in drop or k not in present:
                continue
            var = variable_by_index[k]
            if var == "DTR":
                every = [ds for ds in study.datasets("Tmax") if ds in study.datasets("Tmin")]
                selected = [ds for ds in best.get("Tmax", []) if ds in every]
            else:
                every, selected = study.datasets(var), best.get(var, [])
            products = every if all_datasets else selected
            if omit_empty and not _informative_products(obs_years.loc[k], products):
                products = _informative_products(obs_years.loc[k], every)
                if not products:
                    continue
                used_alternates = True
            panels[k] = products
        if not panels:
            continue
        square = omit_empty and len(panels) < len(idx)
        ncol = min(5, int(np.ceil(np.sqrt(len(panels))))) if square else 5
        nrow = (len(panels) + ncol - 1) // ncol
        if square:
            fig = plt.figure(figsize=(_mm(174), _mm(174)))
            grid = fig.add_gridspec(nrow, 2 * ncol, left=0.105, right=0.97, bottom=0.11, top=0.89,
                                   wspace=0.67, hspace=1.03 if all_datasets else 0.75)
            axes = [fig.add_subplot(grid[row, span]) for row, _, span in _centered_cells(len(panels), ncol)]
        else:
            fig, grid = plt.subplots(nrow, ncol, figsize=(_mm(174), _mm((50 if all_datasets else 38) * nrow)),
                                     gridspec_kw={"wspace": 0.55, "hspace": 1.05 if all_datasets else 0.55})
            axes = grid.ravel()
        for ax, (k, products) in zip(axes, panels.items()):
            n = _etccdi_panel(ax, obs_years.loc[k], products, rng, compact=not all_datasets)
            if all_datasets and n > 2:
                for t in ax.get_xticklabels():
                    t.set_rotation(90); t.set_fontsize(5.5)
            ax.set_title(k, fontsize=7, fontweight="bold")
            ax.set_ylabel(ALL_INDICES[k][0], fontsize=6)
            ax.tick_params(axis="y", labelsize=5.5)
        for ax in axes[len(panels):]:
            ax.set_axis_off()
        opted = study.cfg["step2_etccdi"]
        head = "All candidate products" if all_datasets else "Products ranked first in daily validation"
        if used_alternates:
            head = "Daily leaders and eligible alternatives"
        note = (f"ETCCDI indices on paired years. {head}\n"
                f"{opted['station_series'].title()} aggregation, {opted['support']} station–day support, "
                f"{opted['min_annual_fraction']:.0%} minimum annual coverage. Dots show individual years.")
        title_y = 0.965 if square else (1.03 if nrow <= 2 else (0.96 if all_datasets else 0.97))
        fig.suptitle(note, fontsize=6.8 if square else 6.3, y=title_y)
        _save(fig, study, f"figS_etccdi_boxplots_all_{g}" if all_datasets else f"fig_etccdi_boxplots_{g}",
              bbox_inches=fig.bbox_inches if square else None)


# ---------------------------------------------------------------- IPTA
def _pair(points, var, st, ds):
    p = points[(points.variable == var) & (points.station == st) & (points.dataset == ds)]
    return p.set_index("month").reindex(range(1, 13)) if len(p) else None


def _month_annotations(ax, pair):
    """Place one-letter month labels near observation markers in display coordinates."""
    ax.apply_aspect()
    fig = ax.figure
    pixels_per_point = fig.dpi / 72
    renderer = fig.canvas.get_renderer()
    props = FontProperties(size=8.3)
    bounds = ax.get_window_extent().padded(-3 * pixels_per_point)
    observed = pair[["obs_first_half", "obs_second_half"]].to_numpy()
    products = pair[["dataset_first_half", "dataset_second_half"]].to_numpy()
    markers = ax.transData.transform(np.vstack((observed, products)))
    anchors = markers[:len(observed)]
    offsets = [(-12, 8), (12, -8), (-12, -8), (12, 8)]
    offsets.extend(sorted(((x, y) for x in range(-60, 61, 6) for y in range(-54, 55, 6)
                           if max(abs(x), abs(y)) >= 12), key=lambda offset: offset[0] ** 2 + offset[1] ** 2))
    occupied = []
    for month, xy, anchor in zip(pair.index, observed, anchors):
        label = MONTHS[month - 1][0]
        text_width, text_height, _ = renderer.get_text_width_height_descent(label, props, ismath=False)
        width = text_width + 4 * pixels_per_point
        height = max(text_height, props.get_size_in_points() * pixels_per_point) + 3 * pixels_per_point
        for dx, dy in offsets:
            cx, cy = anchor + pixels_per_point * np.array([dx, dy])
            box = Bbox.from_bounds(cx - width / 2, cy - height / 2, width, height)
            if not (bounds.contains(*box.min) and bounds.contains(*box.max)):
                continue
            if any(box.overlaps(other) for other in occupied) or any(box.contains(*p) for p in markers):
                continue
            occupied.append(box)
            ax.annotate(label, xy, (dx, dy), textcoords="offset points", ha="center", va="center",
                        fontproperties=props, color="#353535", zorder=5,
                        bbox={"facecolor": "white", "edgecolor": "none", "pad": 0.5},
                        arrowprops={"arrowstyle": "-", "color": "#88837D", "linewidth": 0.45,
                                    "shrinkA": 2.5, "shrinkB": 3})
            break
        else:
            ax.annotate(label, xy, (8, 8), textcoords="offset points", fontproperties=props, color="#353535")


def _wide_ipta_polygons(study, points, var, stations):
    products = study.datasets(var)
    station_columns = min(2, len(stations))
    rows = (len(stations) + station_columns - 1) // station_columns
    height = 3.03 * rows + 1.0
    width = 3.05 * station_columns * len(products) + 0.65
    fig, axes = plt.subplots(rows, station_columns * len(products), figsize=(width, height), squeeze=False)
    fig.subplots_adjust(left=0.077, right=0.981, bottom=0.75 / height, top=1 - 1.25 / height, wspace=0.30, hspace=0.63)
    values = points[["obs_first_half", "obs_second_half", "dataset_first_half", "dataset_second_half"]].to_numpy()
    lo, hi = np.nanmin(values), np.nanmax(values)
    padding = max(0.05, (hi - lo) * 0.075)
    limits = (lo - padding, hi + padding)
    for i in range(rows * station_columns):
        row, col = divmod(i, station_columns)
        panels = axes[row, col * len(products):(col + 1) * len(products)]
        if i >= len(stations):
            for ax in panels:
                ax.set_axis_off()
            continue
        station = stations[i]
        for ax, product in zip(panels, products):
            ax.set_xlim(limits)
            ax.set_ylim(limits)
            ax.set_aspect("equal")
            ax.apply_aspect()
            ax.set_title(product, fontsize=10, fontweight="semibold", color=COLORS[product], pad=6)
            ax.tick_params(labelsize=8)
            ax.grid(color="#EEEEEB", linewidth=0.55, zorder=0)
            pair = _pair(points, var, station, product)
            if pair is None:
                ax.text(0.5, 0.5, "Insufficient coverage", transform=ax.transAxes, ha="center", fontsize=8)
                continue
            eligible = pair.dropna()
            ax.plot(limits, limits, color="#767676", linestyle="--", linewidth=0.8, zorder=1)
            for columns, source in ((["obs_first_half", "obs_second_half"], "Obs"),
                                    (["dataset_first_half", "dataset_second_half"], product)):
                x, y = pair[columns].to_numpy().T
                ax.plot(np.r_[x, x[0]], np.r_[y, y[0]], color=COLORS[source], linewidth=1.05, zorder=2)
                ax.scatter(*eligible[columns].to_numpy().T, s=19, marker=MARKERS[source], edgecolor=COLORS[source],
                           facecolor="white" if source == "Obs" else COLORS[source], linewidth=0.8, zorder=3)
            _month_annotations(ax, eligible)
            if len(eligible) < 12:
                ax.text(0.03, 0.97, f"{len(eligible)}/12 months", transform=ax.transAxes,
                        va="top", fontsize=7.5, color="#484848")
        left, right = panels[0].get_position(), panels[-1].get_position()
        fig.text((left.x0 + right.x1) / 2, max(left.y1, right.y1) + 0.33 / height,
                 _station_label(study, station), ha="center", va="bottom", fontsize=11, fontweight="bold")
    halves = study.cfg["step3_trends"]["ipta_halves"][var]
    unit = "mm/month" if var == "PCP" else "°C"
    first = "-".join(map(str, halves["first"]))
    second = "-".join(map(str, halves["second"]))
    fig.supxlabel(f"{first} ({unit})", fontsize=11, y=0.29 / height)
    fig.supylabel(f"{second} ({unit})", fontsize=11, x=0.025)
    fig.suptitle(f"{VAR_LABEL[var]} IPTA", fontsize=17, fontweight="bold", y=1 - 0.12 / height)
    reference = Line2D([], [], color="#767676", linestyle="--", linewidth=0.9, label="1:1 line")
    fig.legend([*_source_handles(["Obs", *products]), reference],
               ["Observations", *products, "1:1 line"], loc="upper center", bbox_to_anchor=(0.5, 1 - 0.47 / height),
               ncol=len(products) + 2, fontsize=9)
    fig.text(0.53, 0.075 / height, "Lines connect consecutive calendar months. Gaps indicate excluded months.",
             ha="center", fontsize=8, color="#484848")
    _save(fig, study, f"fig_ipta_polygons_{var}")


def ipta_polygons(study: Study, points: pd.DataFrame, skipped: pd.DataFrame):
    _style(study)
    for var in study.cfg["variables"]:
        sub = points[points.variable == var]
        if sub.empty:
            continue
        sts = [s for s in study.var_stations(var) if s in set(sub.station)]
        if _wide_stations(study):
            _wide_ipta_polygons(study, sub, var, sts)
            continue
        few_months = (_omit_uninformative(study)
                      and sub.groupby(["station", "dataset"]).month.nunique().max() <= 2)
        dsets = study.datasets(var)
        fig, axes = plt.subplots(len(sts), len(dsets), figsize=(_mm(174), _mm(174 / len(dsets) * len(sts))),
                                 gridspec_kw={"wspace": 0.35, "hspace": 0.3}, squeeze=False)
        axis_points = sub if few_months else points[points.variable.isin(_group(var))]
        vals = axis_points[["obs_first_half", "obs_second_half", "dataset_first_half", "dataset_second_half"]].values
        lo, hi = np.nanmin(vals), np.nanmax(vals)
        pad = max(0.05 * (hi - lo), 0.05) if few_months else 0.05 * (hi - lo)
        lo, hi = lo - pad, hi + pad
        if few_months:
            fig.subplots_adjust(top=0.83)
        for i, st in enumerate(sts):
            for j, ds in enumerate(dsets):
                ax = axes[i, j]
                p = _pair(sub, var, st, ds)
                product_color = COLORS[ds]
                if i == 0:
                    ax.set_title(ds, fontsize=7.5, fontweight="bold", color=product_color)
                if p is None:
                    ax.set_axis_off()
                    ax.text(0.5, 0.5, "not computed", transform=ax.transAxes, ha="center", fontsize=6, color="#606060")
                    continue
                ax.plot([lo, hi], [lo, hi], color="#C00000", lw=0.6, zorder=1)
                q = p.dropna()
                for xcol, ycol, c, filled in [("obs_first_half", "obs_second_half", COLORS["Obs"], False),
                                              ("dataset_first_half", "dataset_second_half", product_color, True)]:
                    x, y = p[xcol].values, p[ycol].values
                    ax.plot(np.append(x, x[0]), np.append(y, y[0]), color=c, lw=0.8, zorder=2)
                    ax.scatter(q[xcol], q[ycol], s=7, zorder=3, facecolor=c if filled else "white", edgecolor=c, lw=0.6)
                if len(q) < 12:
                    ax.text(0.03, 0.96, f"{len(q)}/12 months", transform=ax.transAxes,
                            va="top", fontsize=5.5, color="#484848")
                ax.set_xlim(lo, hi); ax.set_ylim(lo, hi); ax.set_aspect("equal")
                if few_months:
                    _month_annotations(ax, q)
                else:
                    for k, r in q.iterrows():
                        ax.annotate(MONTHS[k - 1][0], (r.obs_first_half, r.obs_second_half), xytext=(-4, 3),
                                    textcoords="offset points", fontsize=4.5, color="#404040")
                ax.tick_params(labelsize=5.5)
                h = study.cfg["step3_trends"]["ipta_halves"][var]
                w1, w2 = f"{h['first'][0]}–{h['first'][1]}", f"{h['second'][0]}–{h['second'][1]}"
                a1, a2 = q.first_half_years.iloc[0], q.second_half_years.iloc[0]
                if (a1, a2) != (w1, w2):      # years actually available in this pair
                    ax.text(0.96, 0.04, f"data: {a1} / {a2}", transform=ax.transAxes, ha="right", va="bottom", fontsize=4.8, color="#606060")
                if j == 0:
                    ax.set_ylabel(f"{study.code(st)}\n{w2}", fontsize=6.5)
                if i == len(sts) - 1:
                    ax.set_xlabel(w1, fontsize=6.5)
        unit = "mm/month" if var == "PCP" else "°C"
        note = ""
        miss = skipped[skipped.variable == var]
        gone = [study.code(s) for s in study.var_stations(var) if s not in sts]
        if few_months:
            fig.suptitle(f"{VAR_LABEL[var]} IPTA on eligible months ({unit})\n"
                         "Black open markers show observations. Coloured markers show gridded products.",
                         fontsize=8, y=0.98)
            if gone:
                fig.text(0.5, 0.025, f"Insufficient coverage at stations {', '.join(gone)}.",
                         ha="center", fontsize=6.5)
        else:
            if gone:
                note = f"; station {', '.join(gone)} not shown ({miss[miss.station.isin([s for s in study.var_stations(var) if s not in sts])].reason.iloc[0]})"
            fig.suptitle(f"{VAR_LABEL[var]} – IPTA [{unit}]. Black (open) = observed, colour = dataset{note}", fontsize=7, y=0.93)
        _save(fig, study, f"fig_ipta_polygons_{var}")


def _wide_ipta_change(study, points, stations_by_variable):
    variables = list(stations_by_variable)
    columns = min(4, max(map(len, stations_by_variable.values())))
    row_counts = [(len(stations_by_variable[v]) + columns - 1) // columns for v in variables]
    section_heights = [2.32 * rows + 0.65 for rows in row_counts]
    height = sum(section_heights) + 1.05
    fig = plt.figure(figsize=(columns * 3.35 + 0.65, height))
    outer = fig.add_gridspec(len(variables), 1, left=0.077, right=0.977,
                            bottom=0.48 / height, top=1 - 1.23 / height, hspace=0.38,
                            height_ratios=section_heights)
    for group, var in enumerate(variables):
        stations = stations_by_variable[var]
        section = outer[group].subgridspec(row_counts[group], 2 * columns, wspace=0.54, hspace=0.70)
        axes = []
        products = study.datasets(var)
        for station, (row, col, span) in zip(stations, _centered_cells(len(stations), columns)):
            ax = fig.add_subplot(section[row, span], sharey=axes[0] if axes else None)
            axes.append(ax)
            pairs = {product: _pair(points, var, station, product) for product in products}
            pairs = {name: pair for name, pair in pairs.items() if pair is not None}
            ax.set_title(_station_label(study, station), fontsize=10, fontweight="semibold")
            ax.axhline(0, color="#898681", linewidth=0.7)
            ax.grid(axis="y", color="#EAEAE7", linewidth=0.55)
            if pairs:
                observed = max(pairs.values(), key=lambda p: p.obs_first_half.notna().sum())
                deltas = {"Obs": observed.obs_second_half - observed.obs_first_half,
                          **{name: pair.dataset_second_half - pair.dataset_first_half for name, pair in pairs.items()}}
                for name, delta in deltas.items():
                    ax.plot(delta.index, delta, color=COLORS[name], linewidth=1.1, marker=MARKERS[name],
                            markersize=3.8, markerfacecolor="white" if name == "Obs" else COLORS[name],
                            markeredgewidth=0.65, zorder=3 if name == "Obs" else 2)
            else:
                ax.text(0.5, 0.5, "Insufficient coverage", transform=ax.transAxes, ha="center", fontsize=8)
            ax.set_xlim(0.6, 12.4)
            ax.set_xticks(range(1, 13), [month[0] for month in MONTHS], fontsize=9)
            ax.tick_params(axis="y", labelsize=8, labelleft=col == 0)
            if col == 0:
                ax.set_ylabel("mm/month" if var == "PCP" else "°C", fontsize=9)
        section_top = axes[0].get_position().y1
        fig.text(0.077, section_top + 0.32 / height, VAR_LABEL[var], fontsize=13, fontweight="bold", va="bottom")
    headers = [study.cfg["step3_trends"]["ipta_halves"][var] for var in variables]
    h = headers[0]
    first = "-".join(map(str, h["first"]))
    second = "-".join(map(str, h["second"]))
    subtitle = f"{second} minus {first}" if all(x == h for x in headers) else "Second half minus first half"
    fig.suptitle("Change in monthly means", fontsize=17, fontweight="bold", y=1 - 0.10 / height)
    fig.text(0.5, 1 - 0.44 / height, subtitle, ha="center", fontsize=10, color="#454545")
    sources = ["Obs"] + list(dict.fromkeys(product for v in variables for product in study.datasets(v)))
    fig.legend(handles=_source_handles(sources), loc="upper center", bbox_to_anchor=(0.5, 1 - 0.55 / height),
               ncol=len(sources), fontsize=9)
    _save(fig, study, "fig_ipta_monthly_change")


def ipta_change(study: Study, points: pd.DataFrame):
    if points.empty:
        return
    _style(study)
    vars_ = list(study.cfg["variables"])
    sts = [s for s in study.stations.index if s in set(points.station)]
    if _omit_uninformative(study):
        available = points.groupby("variable").station.agg(set).to_dict()
        stations_by_variable = {var: [s for s in sts if s in available[var]] for var in vars_ if var in available}
        _wide_ipta_change(study, points, stations_by_variable)
        return
    if _wide_stations(study):
        _wide_ipta_change(study, points, {var: sts for var in vars_})
        return
    has = {(v, s): not points[(points.variable == v) & (points.station == s)].empty for v in vars_ for s in sts}
    fig, axes = plt.subplots(len(sts), len(vars_), figsize=(_mm(174), _mm(36 * len(sts))), sharex=True,
                             gridspec_kw={"wspace": 0.3, "hspace": 0.35}, squeeze=False)
    for j, var in enumerate(vars_):
        sub = points[points.variable == var]
        for i, st in enumerate(sts):
            ax = axes[i, j]
            if not has[(var, st)]:
                ax.set_axis_off(); continue
            ax.axhline(0, color="#808080", lw=0.5)
            pairs = {ds: _pair(sub, var, st, ds) for ds in study.datasets(var)}
            pairs = {k: v for k, v in pairs.items() if v is not None}
            ref = max(pairs, key=lambda d: pairs[d].obs_first_half.notna().sum())
            po = pairs[ref]
            ax.plot(range(1, 13), po.obs_second_half - po.obs_first_half, color="black", lw=1.0, marker="o", ms=2.2, zorder=5)
            for ds, p in pairs.items():
                ax.plot(range(1, 13), p.dataset_second_half - p.dataset_first_half, color=COLORS[ds], lw=0.8, marker=MARKERS[ds], ms=2)
            ax.set_xticks(range(1, 13), [m[0] for m in MONTHS], fontsize=6)
            ax.tick_params(axis="y", labelsize=6)
            if i == 0:
                h = study.cfg["step3_trends"]["ipta_halves"][var]
                ax.set_title(f"{VAR_LABEL[var]} ({'mm/month' if var == 'PCP' else '°C'})\n"
                             f"{h['second'][0]}–{h['second'][1]} minus {h['first'][0]}–{h['first'][1]}", fontsize=7, fontweight="bold")
            first_col = next(k for k, v in enumerate(vars_) if has[(v, st)])
            if j == first_col:
                ax.set_ylabel(f"{study.code(st)} – {study.stations.loc[st, 'name']}", fontsize=6.5)
    for j, var in enumerate(vars_):   # month labels on the lowest panel of every column
        rows = [i for i, st in enumerate(sts) if has[(var, st)]]
        if rows:
            axes[max(rows), j].tick_params(labelbottom=True)
    for grp in [["PCP"], list(TEMP)]:   # common y scale
        axs = [axes[i, j] for j, v in enumerate(vars_) if v in grp for i, st in enumerate(sts) if has[(v, st)]]
        if axs:
            lo = min(a.get_ylim()[0] for a in axs); hi = max(a.get_ylim()[1] for a in axs)
            for a in axs:
                a.set_ylim(lo, hi)
    srcs = ["Obs"] + list(dict.fromkeys(d for v in vars_ for d in study.datasets(v)))
    handles = [plt.Line2D([], [], color=COLORS[s_], marker=MARKERS[s_], ms=3, lw=0.8, label=s_) for s_ in srcs]
    fig.legend(handles=handles, loc="lower center", ncol=len(srcs), fontsize=6.5, bbox_to_anchor=(0.5, 0.05 if len(sts) > 3 else 0.0))
    fig.suptitle("Change in the monthly mean between the two halves of the period (distance from the IPTA 1:1 line)",
                 fontsize=7, y=0.99 if len(sts) <= 3 else 0.95)
    _save(fig, study, "fig_ipta_monthly_change")


# ---------------------------------------------------------------- Mann-Kendall
def mk_slopes(study: Study, mkt: pd.DataFrame):
    _style(study)
    vars_ = list(study.cfg["variables"])
    sts = list(study.stations.index)
    omit_empty = _omit_uninformative(study)
    if omit_empty:
        mkt = mkt.loc[np.isfinite(mkt.slope_per_decade)]
        available = set(mkt.variable)
        vars_ = [var for var in vars_ if var in available]
        if not vars_:
            return
    wide = _wide_stations(study)
    figsize = (11.5, max(3.7, 0.40 * len(sts) + 1.47)) if wide else (_mm(174), _mm(62))
    marker_area, stroke = (36, 0.85) if wide else (16, 0.7)
    fig, axes = plt.subplots(1, len(vars_), figsize=figsize, gridspec_kw={"wspace": 0.32 if wide else 0.35})
    if wide:
        fig.subplots_adjust(left=0.205, right=0.974, bottom=0.25, top=0.84)
    # axis range per group (Tmax and Tmin share one); values far outside the bulk are drawn at the
    # edge of the axis with their value written next to them (display only, all values stay in the table)
    lims = {}
    for grp in [["PCP"], list(TEMP)]:
        v = mkt[mkt.variable.isin(grp)].slope_per_decade.dropna().values
        if len(v) == 0:
            continue
        q1, q3 = np.percentile(v, [25, 75]); w = 3 * (q3 - q1)
        core = v[(v >= q1 - w) & (v <= q3 + w)]
        lo, hi = min(core.min(), 0), max(core.max(), 0)
        pad = 0.08 * (hi - lo)
        for g in grp:
            lims[g] = (lo - pad, hi + pad)
    for panel, (ax, var) in enumerate(zip(np.atleast_1d(axes), vars_)):
        srcs = ["Obs"] + study.datasets(var)
        sub = mkt[(mkt.variable == var)]
        present = set(sub.station)
        panel_stations = [st for st in sts if st in present] if omit_empty else sts
        lo, hi = lims.get(var, (-1, 1))
        if lo == hi:
            lo, hi = lo - 1, hi + 1
        ax.axvline(0, color="#808080", lw=0.5)
        if wide:
            ax.grid(axis="y", color="#E8E8E4", linewidth=0.6)
            ax.set_axisbelow(True)
        for i, st in enumerate(panel_stations):
            for k, src in enumerate(srcs):
                r = sub[(sub.station == st) & (sub.source == src)]
                y = i + (k - (len(srcs) - 1) / 2) * 0.15
                if r.empty or not np.isfinite(r.iloc[0].get("slope_per_decade", np.nan)):
                    continue
                r = r.iloc[0]
                x, mk_ = r.slope_per_decade, MARKERS[src]
                if x > hi or x < lo:          # off scale: arrow at the edge + value
                    xe = hi if x > hi else lo
                    ax.scatter(xe, y, marker=">" if x > hi else "<", s=marker_area, lw=stroke, zorder=3,
                               facecolor=COLORS[src] if r.significant else "white", edgecolor=COLORS[src], clip_on=False)
                    ax.text(xe - 0.03 * (hi - lo) if x > hi else xe + 0.03 * (hi - lo), y, f"{x:.1f}",
                            fontsize=8 if wide else 5, ha="right" if x > hi else "left", va="center", color=COLORS[src])
                    continue
                ax.scatter(x, y, marker=mk_, s=marker_area, lw=stroke, zorder=3,
                           facecolor=COLORS[src] if r.significant else "white", edgecolor=COLORS[src])
        ax.set_xlim(lo, hi)
        ax.set_yticks(range(len(panel_stations)),
                      [_station_label(study, s) if wide and panel == 0 else study.code(s) for s in panel_stations])
        ax.set_ylim(len(panel_stations) - 0.5, -0.5)
        unit = "mm/month per decade" if var == "PCP" else "°C per decade"
        ax.set_xlabel(f"Sen's slope ({unit})", fontsize=9 if wide else 6.5)
        ax.set_title(VAR_LABEL[var], fontsize=12 if wide else 7.5, fontweight="bold")
        ax.tick_params(labelsize=8 if wide else 6)
        if not wide:
            handles = [Line2D([], [], marker=MARKERS[s], ls="", color=COLORS[s], mfc=COLORS[s], ms=4, label=s) for s in srcs]
            ax.legend(handles=handles, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=3, handletextpad=0.2, columnspacing=0.8)
    if wide:
        sources = ["Obs"] + list(dict.fromkeys(d for var in vars_ for d in study.datasets(var)))
        handles = _source_handles(sources)
        for handle in handles:
            handle.set_linestyle("none")
            handle.set_markerfacecolor(handle.get_color())
        fig.suptitle("Station trends and Sen slopes", fontsize=17, fontweight="bold", y=0.975)
        fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.55, 0.104), ncol=len(handles), fontsize=9)
        fig.text(0.5, 0.067, "Seasonal Kendall on common months. Filled markers indicate adjusted p < 0.05. "
                 "Arrows indicate slopes beyond the axis limits.", ha="center", fontsize=8)
    else:
        fig.text(0.5, -0.2, "Seasonal Kendall and calendar-dated Sen slopes on common months. "
                 "Filled markers indicate p < 0.05 after adjustment for dependence. Arrows indicate off-scale values.",
                 ha="center", fontsize=6)
    _save(fig, study, "fig_mk_sen_slopes")


def mk_series(study: Study, sa: pd.DataFrame, mkt: pd.DataFrame):
    """Calendar-month anomalies with a dated Sen slope where available."""
    _style(study)
    wide = _wide_stations(study)
    omit_empty = _omit_uninformative(study)
    for var in study.cfg["variables"]:
        sts = study.var_stations(var)
        if omit_empty:
            informative = sa.seasonally_adjusted.notna() & sa.seasonally_adjusted.ne(0)
            available = set(sa.loc[(sa.variable == var) & informative, "station"])
            sts = [st for st in sts if st in available]
        require_trend = var in study.cfg["figures"].get("mk_series_require_trend", [])
        if require_trend:
            estimated = set(mkt.loc[(mkt.variable == var) & np.isfinite(mkt.slope_per_decade), "station"])
            sts = [st for st in sts if st in estimated]
        if not sts:
            continue
        srcs = ["Obs"] + study.datasets(var)
        square = require_trend and len(sts) <= 2
        stations_per_row = min(2, len(sts)) if wide else 1
        rows = (len(sts) + stations_per_row - 1) // stations_per_row
        cols = stations_per_row * len(srcs)
        height = 2.15 * rows + 0.85
        size = (2.33 * cols + 0.7, height) if wide else (_mm(174), _mm(28 * len(sts)))
        if square:
            rows, cols = len(srcs), len(sts)
            size = (_mm(174), _mm(174))
        spacious = square or wide
        fig, axes = plt.subplots(rows, cols, figsize=size, sharex=True, sharey=True,
                                 gridspec_kw={"wspace": 0.26 if spacious else 0.12, "hspace": 0.63 if wide and not square else 0.3},
                                 squeeze=False)
        if square:
            fig.subplots_adjust(left=0.14, right=0.97, bottom=0.105, top=0.84)
            for column, station in enumerate(sts):
                axes[0, column].set_title(_station_label(study, station), fontsize=9, fontweight="bold")
        elif wide:
            fig.subplots_adjust(left=0.066, right=0.979, bottom=0.47 / height, top=1 - 1.21 / height)
            for i in range(len(sts), rows * stations_per_row):
                row, col = divmod(i, stations_per_row)
                for ax in axes[row, col * len(srcs):(col + 1) * len(srcs)]:
                    ax.set_axis_off()
        elif omit_empty:
            fig.subplots_adjust(top=1 - 0.46 / fig.get_figheight())
        g = sa[sa.variable.isin(_group(var))].seasonally_adjusted.dropna()
        if len(g):
            pad = max(0.1, 0.03 * (g.max() - g.min()))
            axes[0, 0].set_ylim(g.min() - pad, g.max() + pad)
        for i, st in enumerate(sts):
            row, group = divmod(i, stations_per_row)
            start = group * len(srcs)
            if wide and not square:
                left, right = axes[row, start].get_position(), axes[row, start + len(srcs) - 1].get_position()
                fig.text((left.x0 + right.x1) / 2, left.y1 + 0.25 / height, _station_label(study, st),
                         ha="center", va="bottom", fontsize=11, fontweight="bold")
            for j, src in enumerate(srcs):
                ax = axes[j, i] if square else axes[row, start + j]
                s = sa[(sa.variable == var) & (sa.station == st) & (sa.source == src)]
                r = mkt[(mkt.variable == var) & (mkt.station == st) & (mkt.source == src)]
                if square and i == 0:
                    ax.set_ylabel("Observations" if src == "Obs" else src, fontsize=8, color=COLORS[src])
                if not square and (wide or i == 0):
                    ax.set_title("Observations" if wide and src == "Obs" else src, fontsize=9 if wide else 7,
                                 fontweight="semibold" if wide else "bold", color=COLORS[src], pad=4 if wide else None)
                if j == 0 and not spacious:
                    ax.set_ylabel(study.code(st), fontsize=6.5)
                ax.tick_params(labelsize=8 if spacious else 5.5)
                if spacious:
                    ax.axhline(0, linewidth=0.45, color="#ACA6A0", zorder=1)
                if s.empty:
                    continue
                t, v = pd.to_datetime(s.date), s.seasonally_adjusted.values
                valid = np.isfinite(v)
                isolated = np.flatnonzero(valid & ~np.r_[False, valid[:-1]] & ~np.r_[valid[1:], False])
                ax.plot(t, v, color=COLORS[src], lw=0.65 if spacious else 0.4, marker="o",
                        markeredgewidth=0, markersize=3.1 if spacious else 2.8, markevery=isolated)
                r = r.iloc[0]
                if r.significant and np.isfinite(r.slope_per_month):
                    x = (t.dt.year * 12 + t.dt.month).to_numpy()
                    selected = t.dt.month.isin([MONTHS.index(month) + 1 for month in r.months_used.split(", ")])
                    baseline = np.nanmedian((v - r.slope_per_month * x)[selected])
                    ax.plot(t, r.slope_per_month * x + baseline, color="#5F5F5F" if wide else "#C00000", ls="--", lw=0.9)
                label = f"Z = {r.Z:.2f}{'*' if r.significant else ''}" if np.isfinite(r.Z) else "Insufficient for trend"
                if r.n_months_tested < len(v):
                    label = f"{r.n_months_tested} of {r.n_months} matched months used\n{label}"
                ax.text(0.025 if spacious else 0.02, 0.96 if spacious else 0.97, label, transform=ax.transAxes, va="top",
                        fontsize=7.5 if spacious else 5,
                        bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.88, "pad": 0.75}
                        if spacious or omit_empty else None)
        for ax in axes[-1]:
            _year_axis(ax, 8 if wide else 4)
        unit = "mm/month" if var == "PCP" else "°C"
        if square:
            fig.suptitle(f"{VAR_LABEL[var]} monthly anomalies ({unit})", fontsize=13, fontweight="bold", y=0.965)
            fig.text(0.5, 0.912, "Dots show isolated months. Red dashed lines indicate adjusted p < 0.05.",
                     ha="center", fontsize=7)
        elif wide:
            fig.suptitle(f"{VAR_LABEL[var]} monthly anomalies", fontsize=17, fontweight="bold", y=1 - 0.10 / height)
            fig.supylabel(unit, fontsize=11, x=0.02)
            fig.text(0.5, 1 - 0.47 / height, "Dots show isolated months. Dashed lines indicate adjusted p < 0.05.",
                     ha="center", fontsize=9)
        else:
            title_y = 1 - 0.04 / fig.get_figheight() if omit_empty else (1.01 if len(sts) <= 3 else 0.96)
            fig.suptitle(f"{VAR_LABEL[var]} – calendar-month anomalies [{unit}]\n"
                         "Dots show isolated months. Red dashed lines indicate adjusted p < 0.05.",
                         fontsize=7, y=title_y)
        _save(fig, study, f"figS_mk_series_{var}", bbox_inches=fig.bbox_inches if square else None)


def sensitivity_figure(study, results):
    if not results or results["sensitivity_etccdi"].empty:
        return
    _style(study)
    rows = results["sensitivity_etccdi"]
    settings = results["sensitivity_scenarios"]
    omit_empty = _omit_uninformative(study)
    if omit_empty:
        rows = rows.loc[(rows.n_years > 0) & rows.bias.notna()]
    order = list(settings.scenario)
    configuration = study.cfg["figures"]
    requested = configuration.get("sensitivity_indices", ["PRCPTOT", "Rx1day", "CDD", "TXx", "TR", "DTR"])
    shown = set(rows["index"]) - set(configuration.get("etccdi_not_shown", []))
    shortlist = [index for index in requested if index in shown]
    if not shortlist:
        return
    ncols = min(3, len(shortlist))
    fig, axes = plt.subplots(int(np.ceil(len(shortlist) / ncols)), ncols, figsize=(9, 3.6 if len(shortlist) <= 3 else 6.3), squeeze=False)
    for ax, name in zip(axes.flat, shortlist):
        candidates = rows[rows["index"] == name]
        present = set(candidates.scenario)
        panel_order = [scenario for scenario in order if scenario in present] if omit_empty else order
        first = candidates.pivot(index="scenario", columns="dataset", values="bias").reindex(panel_order)
        for product in first:
            ax.plot(first[product], np.arange(len(panel_order)), marker=MARKERS[product], color=COLORS[product],
                    label=product, linewidth=0.8, markersize=4)
        years = candidates.groupby("scenario")["n_years"].max().reindex(panel_order).fillna(0).astype(int)
        for row in np.flatnonzero(years.to_numpy() == 0):
            ax.text(0.04, row, "0 paired years", transform=ax.get_yaxis_transform(), va="center",
                    fontsize=6, color="#5B5B5B")
        labels = [f"{name.replace('_', ' ')} ({n})" for name, n in zip(panel_order, years)]
        ax.set_yticks(range(len(panel_order)), labels, fontsize=6)
        ax.set_ylim(len(panel_order) - 0.5, -0.5)
        ax.axvline(0, color="#969696", linewidth=0.7, zorder=0)
        ax.set_title(name, fontsize=9)
        ax.set_xlabel(f"Mean paired bias ({ALL_INDICES[name][0]})", fontsize=7)
        ax.tick_params(axis="x", labelsize=7)
        ax.grid(axis="y", color="#eeeeee", linewidth=0.6)
    for ax in list(axes.flat)[len(shortlist):]:
        ax.set_axis_off()
    products = list(dict.fromkeys(rows.dataset))
    fig.legend(handles=[plt.Line2D([], [], color=COLORS[p], marker=MARKERS[p], linewidth=0.8, markersize=4, label=p) for p in products],
               loc="lower center", ncol=min(5, len(products)), fontsize=7)
    fig.suptitle("Sensitivity of regional extremes to workflow settings", fontsize=12)
    fig.text(0.5, 0.91, "Parentheses show the largest number of paired years within each scenario and index.", ha="center", fontsize=8)
    fig.tight_layout(rect=(0, 0.09, 1, 0.89), w_pad=0.9)
    _save(fig, study, "fig_etccdi_sensitivity")


def run(study: Study, res: dict):
    framework(study)
    etccdi_annual(study, res["etccdi"]["obs_years"], res["validation"]["best"])
    etccdi_annual(study, res["etccdi"]["obs_years"], res["validation"]["best"], all_datasets=True)
    ipta_polygons(study, res["trends"]["ipta_points"], res["trends"]["ipta_skipped"])
    ipta_change(study, res["trends"]["ipta_points"])
    mk_slopes(study, res["trends"]["mk"])
    mk_series(study, res["trends"]["mk_sa"], res["trends"]["mk"])
    sensitivity_figure(study, res["sensitivity"])
