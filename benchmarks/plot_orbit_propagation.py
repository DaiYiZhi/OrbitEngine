#!/usr/bin/env python3
"""Render deterministic figures and Markdown tables from orbit_propagation JSON."""
import argparse
import json
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.ticker import FixedLocator, LogLocator


def configure_fonts():
    candidates = (
        "/usr/share/fonts/opentype/noto/NotoSerifCJK-Regular.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/opentype/noto/NotoSerifCJK-Bold.ttc",
        "/usr/share/fonts/opentype/noto/NotoSansCJK-Bold.ttc",
        "/usr/share/fonts/truetype/noto/NotoSerifCJK-Regular.ttc",
        "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSerifCJK-Regular.ttc",
        "/usr/share/fonts/noto-cjk/NotoSansCJK-Regular.ttc",
        "C:/Windows/Fonts/msyh.ttc",
        "C:/Windows/Fonts/simsun.ttc",
    )
    for candidate in candidates:
        p = Path(candidate)
        if p.exists():
            try:
                font_manager.fontManager.addfont(str(p))
            except OSError:
                pass
    available = {f.name for f in font_manager.fontManager.ttflist}
    chosen = None
    for name in (
        "Noto Serif CJK SC",
        "Noto Serif CJK JP",
        "Source Han Serif SC",
        "SimSun",
        "Noto Sans CJK SC",
        "Noto Sans CJK JP",
        "Microsoft YaHei",
    ):
        if name in available:
            chosen = name
            break
    if chosen:
        plt.rcParams["font.family"] = [chosen, "DejaVu Serif"]
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["mathtext.fontset"] = "stix"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["svg.hashsalt"] = "orbit-propagation-bench"


def save_figure(fig, base_path: Path, fmt: str):
    out_path = base_path.with_suffix("." + fmt)
    kwargs = {"facecolor": "white"}
    if fmt == "png":
        kwargs["dpi"] = 300
    elif fmt == "svg":
        kwargs["metadata"] = {"Date": None, "Creator": None}
    fig.savefig(out_path, **kwargs)
    return out_path


def make_typical_fig(data, base_path: Path, formats):
    horizons_s = data.get("horizons_s", [])
    orbits = data.get("typical_orbits", [])
    if not orbits or not horizons_s:
        return []

    c_origin = "#1f6f9f"
    c_ssb = "#c25e1e"
    c_coast = "#1f6f9f"
    c_adv = "#7a3e9d"

    fig = plt.figure(figsize=(12.2, 10.4), dpi=300, facecolor="white")
    gs_top = fig.add_gridspec(2, 5, left=0.075, right=0.98, top=0.875, bottom=0.545, wspace=0.14, hspace=0.34)
    gs_bot = fig.add_gridspec(2, 5, left=0.075, right=0.98, top=0.390, bottom=0.075, wspace=0.14, hspace=0.34)

    all_err = []
    all_us = []
    for oc in orbits:
        for r in oc["results"]:
            for k in ("err_origin_mm", "err_ssb_mm"):
                v = r.get(k)
                if v is not None and v > 0:
                    all_err.append(v)
            for k in ("coast_origin", "adv_origin"):
                v = r[k]["mean_wall_ms"] * 1000.0
                if v > 0:
                    all_us.append(v)

    def log_bounds(vals, pad_lo=0.35, pad_hi=0.45, floor=1e-6):
        lo = math.floor(math.log10(max(min(vals), floor)) - pad_lo)
        hi = math.ceil(math.log10(max(vals)) + pad_hi)
        return 10.0 ** lo, 10.0 ** hi

    err_lo, err_hi = log_bounds(all_err, 0.25, 0.45, floor=1e-7) if all_err else (1e-6, 1e3)
    us_lo, us_hi = log_bounds(all_us, 0.2, 0.35, floor=1.0) if all_us else (1.0, 1e5)

    title_map = {
        "LEO": "LEO",
        "GEO": "GEO",
        "LLO": "LLO",
        "GTO": "GTO",
        "Escape": "地球逃逸",
        "L1_Halo": r"$L_1$ Halo",
        "L1_Lyapunov": r"$L_1$ Lyapunov",
        "L1_Axial": r"$L_1$ Axial",
        "DRO": "DRO",
        "Lunar_Flyby": "月球借力",
    }

    min_h = min(horizons_s)
    max_h = max(horizons_s)
    xlim_lo = min(2200.0, min_h * 0.65)
    xlim_hi = max(4.2e6, max_h * 1.55)
    xticks = [3600.0, 86400.0, 2592000.0]
    xtick_labels = ["1 h", "1 d", "30 d"]

    ax_a_handles = None
    for idx, oc in enumerate(orbits[:10]):
        row, col = divmod(idx, 5)
        ax = fig.add_subplot(gs_top[row, col])
        if all_err:
            xs_org = [r["horizon_s"] for r in oc["results"] if r.get("err_origin_mm") is not None]
            ys_org = [max(r["err_origin_mm"], err_lo * 1.1) for r in oc["results"] if r.get("err_origin_mm") is not None]
            xs_ssb = [r["horizon_s"] for r in oc["results"] if r.get("err_ssb_mm") is not None]
            ys_ssb = [max(r["err_ssb_mm"], err_lo * 1.1) for r in oc["results"] if r.get("err_ssb_mm") is not None]
            l1, = ax.plot(xs_org, ys_org, color=c_origin, linestyle="-", linewidth=1.4,
                          marker="o", markersize=4.6, markerfacecolor="white", markeredgewidth=1.2,
                          label="OrbitEngine IAS15（地心 Origin 系）")
            l2, = ax.plot(xs_ssb, ys_ssb, color=c_ssb, linestyle="--", linewidth=1.35,
                          marker="s", markersize=4.2, markerfacecolor=c_ssb, markeredgecolor=c_ssb,
                          label="OrbitEngine IAS15（默认 SSB 系）")
            if ax_a_handles is None:
                ax_a_handles = [l1, l2]
        else:
            ax.text(0.5, 0.5, "未计算参考解\n(--skip-ref)", transform=ax.transAxes,
                    ha="center", va="center", fontsize=8, color="#666666")

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(xlim_lo, xlim_hi)
        ax.set_ylim(err_lo, err_hi)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.5)
        ax.xaxis.set_minor_locator(FixedLocator(horizons_s))
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=(), numticks=10))
        ax.grid(True, which="major", linestyle=":", linewidth=0.6, color="#c8cfd6")
        ax.set_title(title_map.get(oc["key"], oc["label"]), fontsize=10, pad=5)
        ax.tick_params(axis="both", which="both", direction="in", top=True, right=True, labelsize=8.5)
        if col != 0:
            ax.set_yticklabels([])
        if col == 0:
            ax.set_ylabel(r"$E_r$ (mm)", fontsize=9.5)

    fig.text(0.525, 0.968, "OrbitEngine 典型轨道外推精度与耗时（DE440 28 天体 Hermite v2，单线程 Release，对比四倍精度 GBS 参考解）",
             ha="center", va="center", fontsize=11.5, fontweight="bold")
    if ax_a_handles:
        fig.legend(handles=ax_a_handles, loc="upper center", bbox_to_anchor=(0.525, 0.941),
                   ncol=2, frameon=False, fontsize=9.5, handlelength=2.8, columnspacing=2.6)
    fig.text(0.525, 0.506, "外推时长", ha="center", va="center", fontsize=9.5)
    fig.text(0.525, 0.481, r"(a) 终点位置误差 $E_r$（无穷范数，单位 mm）", ha="center", va="center", fontsize=10.2)

    ax_b_handles = None
    for idx, oc in enumerate(orbits[:10]):
        row, col = divmod(idx, 5)
        ax = fig.add_subplot(gs_bot[row, col])
        xs = [r["horizon_s"] for r in oc["results"]]
        ys_coast = [r["coast_origin"]["mean_wall_ms"] * 1000.0 for r in oc["results"]]
        ys_adv = [r["adv_origin"]["mean_wall_ms"] * 1000.0 for r in oc["results"]]

        l1, = ax.plot(xs, ys_coast, color=c_coast, linestyle="-", linewidth=1.4,
                      marker="o", markersize=4.6, markerfacecolor="white", markeredgewidth=1.2,
                      label=r"纯终点外推（Host::coast_orbit_to）")
        l2, = ax.plot(xs, ys_adv, color=c_adv, linestyle=":", linewidth=1.45,
                      marker="^", markersize=4.6, markerfacecolor=c_adv, markeredgecolor=c_adv,
                      label=r"含稠密轨迹缓存（World::advance_to）")
        if ax_b_handles is None:
            ax_b_handles = [l1, l2]

        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlim(xlim_lo, xlim_hi)
        ax.set_ylim(us_lo, us_hi)
        ax.set_xticks(xticks)
        ax.set_xticklabels(xtick_labels, fontsize=8.5)
        ax.xaxis.set_minor_locator(FixedLocator(horizons_s))
        ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.yaxis.set_major_locator(LogLocator(base=10.0, numticks=5))
        ax.yaxis.set_minor_locator(LogLocator(base=10.0, subs=(), numticks=10))
        ax.grid(True, which="major", linestyle=":", linewidth=0.6, color="#c8cfd6")
        ax.set_title(title_map.get(oc["key"], oc["label"]), fontsize=10, pad=5)
        ax.tick_params(axis="both", which="both", direction="in", top=True, right=True, labelsize=8.5)
        if col != 0:
            ax.set_yticklabels([])
        if col == 0:
            ax.set_ylabel("耗时 (μs)", fontsize=9.5)

    if ax_b_handles:
        fig.legend(handles=ax_b_handles, loc="upper center", bbox_to_anchor=(0.525, 0.453),
                   ncol=2, frameon=False, fontsize=9.5, handlelength=2.8, columnspacing=2.6)
    fig.text(0.525, 0.036, "外推时长", ha="center", va="center", fontsize=9.5)
    fig.text(0.525, 0.012, "(b) 单船状态外推的单次平均耗时（地心 Origin 系，单位 μs）", ha="center", va="center", fontsize=10.2)

    written = [save_figure(fig, base_path, fmt) for fmt in formats]
    plt.close(fig)
    return written


def make_fleet_fig(data, base_path: Path, formats):
    rows = data.get("fleet_scaling", [])
    horizons_s = data.get("horizons_s", [])
    if not rows:
        return []

    def pick(fleet=None, ships=None, hlabel=None, arch=None, threads=None, shard_size=None, orbit_only=None):
        out = []
        for r in rows:
            if fleet is not None and r["fleet"] != fleet:
                continue
            if ships is not None and r["ships"] != ships:
                continue
            if hlabel is not None and r["horizon_label"] != hlabel:
                continue
            if arch is not None and r["arch"] != arch:
                continue
            if threads is not None and r["threads"] != threads:
                continue
            if shard_size is not None and r["shard_size"] != shard_size:
                continue
            if orbit_only is not None and r["orbit_only"] != orbit_only:
                continue
            out.append(r)
        return out

    def unique_by(entries, key_fn):
        d = {}
        for e in entries:
            d[key_fn(e)] = e
        return sorted(d.values(), key=key_fn)

    fig, axes = plt.subplots(1, 2, figsize=(12.4, 5.1), dpi=300, facecolor="white")
    fig.subplots_adjust(left=0.075, right=0.975, top=0.80, bottom=0.17, wspace=0.26)

    ax = axes[0]
    series_a = [
        ("单 World · 1T (纯终点)", dict(fleet="cislunar", ships=1000, arch="world_coast", threads=1), "#c25e1e", "--", "s", False),
        ("单 World · 6T (纯终点)", dict(fleet="cislunar", ships=1000, arch="world_coast", threads=6), "#1f6f9f", "-", "o", True),
        ("单 World · 6T (含轨迹缓存)", dict(fleet="cislunar", ships=1000, arch="world_adv", threads=6), "#7a3e9d", ":", "^", False),
        ("WorldBatch · 16T / 4船微批 (纯终点)", dict(fleet="cislunar", ships=1000, arch="batch_coast_srt", threads=16, shard_size=4), "#2b8a57", "-", "D", True),
    ]
    plotted_a = False
    for label, flt, color, ls, mk, hollow in series_a:
        pts = unique_by(pick(**flt), lambda e: e["horizon_s"])
        if not pts:
            continue
        plotted_a = True
        xs = [p["horizon_s"] for p in pts]
        ys = [p["timing"]["median_wall_ms"] for p in pts]
        ax.plot(xs, ys, color=color, linestyle=ls, linewidth=1.6, marker=mk, markersize=5.2,
                markerfacecolor="white" if hollow else color, markeredgewidth=1.3, label=label)

    if plotted_a:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([3600.0, 21600.0, 86400.0, 259200.0, 604800.0, 2592000.0])
        ax.set_xticklabels(["1 h", "6 h", "1 d", "3 d", "7 d", "30 d"], fontsize=8.8)
        if horizons_s:
            ax.xaxis.set_minor_locator(FixedLocator(horizons_s))
            ax.xaxis.set_minor_formatter(plt.NullFormatter())
        ax.legend(loc="upper left", fontsize=7.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#d8dee4")
    else:
        ax.text(0.5, 0.5, "无 1,000 船多时长数据", transform=ax.transAxes,
                ha="center", va="center", fontsize=9, color="#666666")
    ax.set_xlabel("外推时长", fontsize=9.8)
    ax.set_ylabel("整批中位耗时 (ms)", fontsize=9.8)
    ax.set_title("(a) 1,000 艘地月 8 层混合舰队（1 h – 30 d）", fontsize=10.5, pad=8)
    ax.grid(True, which="major", linestyle=":", linewidth=0.65, color="#c8cfd6")
    ax.tick_params(direction="in", which="both", top=True, right=True, labelsize=8.8)

    ax = axes[1]
    series_b = [
        ("地月混合 · 单 World 1T", dict(fleet="cislunar", hlabel="1d", arch="world_coast", threads=1), "#c25e1e", "--", "s", False),
        ("地月混合 · 单 World 6T", dict(fleet="cislunar", hlabel="1d", arch="world_coast", threads=6), "#1f6f9f", "-", "o", True),
        ("地月混合 · Batch 16T (4船微批)", dict(fleet="cislunar", hlabel="1d", arch="batch_coast_srt", threads=16, shard_size=4), "#2b8a57", "-", "D", True),
        ("纯 LEO · Batch 16T (4船微批)", dict(fleet="leo", hlabel="1d", arch="batch_coast_srt", threads=16, shard_size=4), "#d9921c", "-.", "v", False),
        ("纯 GEO · Batch 16T (4船微批)", dict(fleet="geo", hlabel="1d", arch="batch_coast_srt", threads=16, shard_size=4), "#6d597a", ":", "^", False),
    ]
    plotted_b = False
    for label, flt, color, ls, mk, hollow in series_b:
        pts = unique_by(pick(**flt), lambda e: e["ships"])
        if not pts:
            continue
        plotted_b = True
        xs = [p["ships"] for p in pts]
        ys = [p["timing"]["median_wall_ms"] * 1000.0 / p["ships"] for p in pts]
        ax.plot(xs, ys, color=color, linestyle=ls, linewidth=1.6, marker=mk, markersize=5.2,
                markerfacecolor="white" if hollow else color, markeredgewidth=1.3, label=label)

    if plotted_b:
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([1, 16, 64, 256, 1000, 2000, 5000])
        ax.set_xticklabels(["1", "16", "64", "256", "1000", "2000", "5000"], fontsize=8.8)
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.legend(loc="best", fontsize=7.9, frameon=True, facecolor="white", framealpha=0.92, edgecolor="#d8dee4")
    else:
        ax.text(0.5, 0.5, "无 1 d 规模扩展数据", transform=ax.transAxes,
                ha="center", va="center", fontsize=9, color="#666666")
    ax.set_xlabel("航天器数量 N", fontsize=9.8)
    ax.set_ylabel("单船均摊中位耗时 (μs/ship)", fontsize=9.8)
    ax.set_title("(b) 航天器规模扩展曲线（外推 1 d，纯终点模式）", fontsize=10.5, pad=8)
    ax.grid(True, which="major", linestyle=":", linewidth=0.65, color="#c8cfd6")
    ax.tick_params(direction="in", which="both", top=True, right=True, labelsize=8.8)

    fig.suptitle("OrbitEngine 大规模航天器轨道外推吞吐与扩展性（DE440 28 天体，Release，无碰撞）",
                 fontsize=12.0, fontweight="bold", y=0.93)
    written = [save_figure(fig, base_path, fmt) for fmt in formats]
    plt.close(fig)
    return written


def _fmt_sci(v, digits=2):
    if v is None:
        return "—"
    return f"{v:.{digits}e}"


def _fmt_fix(v, digits=2):
    if v is None:
        return "—"
    return f"{v:.{digits}f}"


def build_markdown_tables(data) -> str:
    lines = []
    orbits = data.get("typical_orbits", [])
    if orbits:
        key_labels = ["1h", "1d", "7d", "30d"]
        lines.append("### 典型轨道关键节点汇总（1 h / 1 d / 7 d / 30 d；误差 mm，平均耗时 μs）")
        lines.append("")
        lines.append("| 轨道 | 1 h 误差 (Origin / SSB) | 1 h 耗时 (纯终点 / 含缓存) | 1 d 误差 (Origin / SSB) | 1 d 耗时 (纯终点 / 含缓存) | 7 d 误差 (Origin / SSB) | 7 d 耗时 (纯终点 / 含缓存) | 30 d 误差 (Origin / SSB) | 30 d 耗时 (纯终点 / 含缓存) |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|---:|---:|")
        for oc in orbits:
            by_label = {r["label"]: r for r in oc["results"]}
            if not all(k in by_label for k in key_labels):
                continue
            cells = [oc["label"]]
            for kl in key_labels:
                r = by_label[kl]
                cells.append(f"{_fmt_sci(r.get('err_origin_mm'), 2)} / {_fmt_sci(r.get('err_ssb_mm'), 2)}")
                cells.append(f"{r['coast_origin']['mean_wall_ms']*1000:.1f} / {r['adv_origin']['mean_wall_ms']*1000:.1f}")
            lines.append("| " + " | ".join(cells) + " |")
        lines.append("")
        lines.append("### 完整典型轨道明细表（地心 Origin 系 vs 默认 SSB 系）")
        lines.append("")
        lines.append("| 轨道 | 外推时长 | Origin $E_r$ (mm) | SSB $E_r$ (mm) | 纯终点 `coast_orbit_to` (μs) | 含缓存 `advance_to` (μs) | SSB `coast_orbit_to` (μs) |")
        lines.append("|---|---:|---:|---:|---:|---:|---:|")
        for oc in orbits:
            for r in oc["results"]:
                lines.append(
                    f"| {oc['label']} | {r['label']} | {_fmt_sci(r.get('err_origin_mm'), 3)} | "
                    f"{_fmt_sci(r.get('err_ssb_mm'), 3)} | {r['coast_origin']['mean_wall_ms']*1000:.1f} | "
                    f"{r['adv_origin']['mean_wall_ms']*1000:.1f} | {r['coast_ssb']['mean_wall_ms']*1000:.1f} |"
                )
        lines.append("")

    fs = data.get("fleet_scaling", [])
    if fs:
        def find_last(**kw):
            matches = [r for r in fs if all(r.get(k) == v for k, v in kw.items())]
            return matches[-1] if matches else None

        cis_1000_labels = []
        for hl in data.get("horizon_labels", []):
            if find_last(fleet="cislunar", ships=1000, horizon_label=hl, arch="world_coast", threads=1):
                cis_1000_labels.append(hl)
        if cis_1000_labels:
            lines.append("### 1,000 艘地月 8 层混合舰队（1 h – 30 d）")
            lines.append("")
            lines.append("| 外推时长 | 单 World 1T 纯终点 (ms) | 单 World 6T 纯终点 (ms) | 单 World 6T 含缓存 (ms) | Batch 16T/4船微批 纯终点 (ms) | Batch 相对 1T 加速 | Batch 单船均摊 (μs/ship) |")
            lines.append("|---|---:|---:|---:|---:|---:|---:|")
            for hl in cis_1000_labels:
                w1 = find_last(fleet="cislunar", ships=1000, horizon_label=hl, arch="world_coast", threads=1)
                w6 = find_last(fleet="cislunar", ships=1000, horizon_label=hl, arch="world_coast", threads=6)
                w6a = find_last(fleet="cislunar", ships=1000, horizon_label=hl, arch="world_adv", threads=6)
                b = find_last(fleet="cislunar", ships=1000, horizon_label=hl, arch="batch_coast_srt", threads=16, shard_size=4)
                t1 = w1["timing"]["median_wall_ms"] if w1 else None
                t6 = w6["timing"]["median_wall_ms"] if w6 else None
                t6a = w6a["timing"]["median_wall_ms"] if w6a else None
                tb = b["timing"]["median_wall_ms"] if b else None
                sp = f"{t1/tb:.2f}×" if (t1 is not None and tb is not None and tb > 0) else "—"
                per = f"{tb:.2f}" if tb is not None else "—"
                lines.append(f"| {hl} | {_fmt_fix(t1)} | {_fmt_fix(t6)} | {_fmt_fix(t6a)} | {_fmt_fix(tb)} | {sp} | {per} |")
            lines.append("")

        fleet_names = [("cislunar", "地月 8 层混合"), ("leo", "纯 LEO"), ("geo", "纯 GEO")]
        scale_rows = []
        for fk, fname in fleet_names:
            ships_list = sorted({r["ships"] for r in fs if r["fleet"] == fk and r["horizon_label"] == "1d"})
            for n in ships_list:
                w1 = find_last(fleet=fk, ships=n, horizon_label="1d", arch="world_coast", threads=1)
                w6 = find_last(fleet=fk, ships=n, horizon_label="1d", arch="world_coast", threads=6)
                b = find_last(fleet=fk, ships=n, horizon_label="1d", arch="batch_coast_srt", threads=16, shard_size=4)
                cands = [x["timing"]["median_wall_ms"] for x in (w1, w6, b) if x is not None]
                if not cands:
                    continue
                best = min(cands)
                scale_rows.append(
                    f"| {fname} | {n} | {_fmt_fix(w1['timing']['median_wall_ms'] if w1 else None)} | "
                    f"{_fmt_fix(w6['timing']['median_wall_ms'] if w6 else None)} | "
                    f"{_fmt_fix(b['timing']['median_wall_ms'] if b else None)} | "
                    f"{best*1000.0/n:.2f} | {n/(best/1000.0):.1f} |"
                )
        if scale_rows:
            lines.append("### 航天器数量扩展曲线（外推 1 d，纯终点 `coast_orbit_to` 中位数）")
            lines.append("")
            lines.append("| 舰队构型 | N | 单 World 1T (ms) | 单 World 6T (ms) | Batch 16T/4船微批 (ms) | 最优单船均摊 (μs/ship) | 最优吞吐 (ships/s) |")
            lines.append("|---|---:|---:|---:|---:|---:|---:|")
            lines.extend(scale_rows)
            lines.append("")
        elif not cis_1000_labels:
            lines.append("### 舰队运行明细")
            lines.append("")
            lines.append("| 舰队 | N | 时长 | 架构 | 线程 | 分片 | 中位耗时 (ms) | 单船均摊 (μs/ship) |")
            lines.append("|---|---:|---:|---|---:|---:|---:|---:|")
            for r in fs:
                t = r["timing"]["median_wall_ms"]
                lines.append(
                    f"| {r['fleet']} | {r['ships']} | {r['horizon_label']} | `{r['arch']}` | "
                    f"{r['threads']} | {r['shard_size']} | {t:.2f} | {t*1000.0/r['ships']:.2f} |"
                )
            lines.append("")

    ab = data.get("ablation_1000_1h", [])
    if ab:
        lines.append("### N = 1,000, 外推 1 h 横向配置对照")
        lines.append("")
        lines.append("| 配置 | 中位耗时 (ms) | 单船均摊 (μs/ship) | 进程 CPU (ms) | 说明 |")
        lines.append("|---|---:|---:|---:|---|")
        for r in ab:
            t = r["timing"]["median_wall_ms"]
            cpu = r["timing"]["median_cpu_ms"]
            lines.append(f"| `{r['name']}` | {t:.2f} | {t:.2f} | {cpu:.2f} | {r['note']} |")
        lines.append("")

    return "\n".join(lines)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", required=True, help="Path to orbit_propagation JSON results")
    parser.add_argument("--out-dir", help="Optional output directory for figures")
    parser.add_argument("--formats", default="png,svg", help="Comma-separated formats: png,svg,pdf")
    parser.add_argument("--prefix", default="orbit-propagation", help="Filename prefix for generated figures")
    parser.add_argument("--tables", help="Optional output path for Markdown summary tables")
    args = parser.parse_args()

    formats = [f.strip().lower() for f in args.formats.split(",") if f.strip()]
    for fmt in formats:
        if fmt not in ("png", "svg", "pdf"):
            raise SystemExit(f"Unsupported format: {fmt}")

    data = json.loads(Path(args.input).read_text(encoding="utf-8"))
    if args.out_dir:
        configure_fonts()
        out_dir = Path(args.out_dir)
        out_dir.mkdir(parents=True, exist_ok=True)
        generated = []
        generated.extend(make_typical_fig(data, out_dir / f"{args.prefix}-typical", formats))
        generated.extend(make_fleet_fig(data, out_dir / f"{args.prefix}-fleet", formats))
        for p in generated:
            print(f"Generated {p}")
    if args.tables:
        tpath = Path(args.tables)
        tpath.parent.mkdir(parents=True, exist_ok=True)
        tpath.write_text(build_markdown_tables(data), encoding="utf-8", newline="\n")
        print(f"Generated {tpath}")


if __name__ == "__main__":
    main()
