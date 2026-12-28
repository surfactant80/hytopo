from __future__ import annotations

import os
from collections import defaultdict
from pathlib import Path
import csv
from typing import Any, Optional


def overview(config, nuc, phase, tracker, n_frames, elapsed):
    from .config import COMPLETE_TYPES

    en = []
    zh = []

    def line(english, chinese):
        en.append(english)
        zh.append(chinese)

    def heading(english, chinese):
        en.extend(["", english, "-" * len(english)])
        zh.extend(["", "## " + chinese, ""])

    line("HYTOPO   |   Hydrate analysis", "# HyTopo 水合物轨迹分析")
    with open(config.output.timeseries_path, encoding="utf8") as f:
        reader = csv.DictReader(f, delimiter="\t")
        first = last = next(reader, None)
        for last in reader:
            pass
    if not first:
        return "No observations", "无有效观测"
    name = os.path.basename(config.trajectory.traj or config.trajectory.top)
    interval = f"{float(first['Time(ps)'])/1000:g}–{float(last['Time(ps)'])/1000:g} ns"
    line(
        f"{name} | {interval} | {n_frames:,} samples | analysis {elapsed:.1f} s",
        f"{name} · {interval} · {n_frames:,} 帧 · 分析耗时 {elapsed:.1f} 秒（不含最终报告）",
    )
    if config.trajectory.source_warning:
        line(
            "WARNING: " + config.trajectory.source_warning,
            "**输入警告：轨迹步长与同名 MDP 不一致。结构分析使用轨迹时间，不能据此启动承诺概率模拟。**",
        )
    heading("Structural changes", "结构变化")
    if config.run_hop:
        values = f"{float(first['H_total']):.2%} → {float(last['H_total']):.2%}"
        line("Hydrate-like fraction: " + values, "类水合物水分子比例：" + values)
    if config.find_cages:
        a, b = [
            sum(int(row.get(k, 0)) for k in COMPLETE_TYPES) for row in (first, last)
        ]
        text = f"{a} → {b} ({b-a:+d})"
        line("Closed cages: " + text, "完整笼（含未匹配客体的笼）：" + text)
        partial = int(last["total_cages"]) - b
        if not config.cage.standard_only and config.cage.search != "water":
            line(f"Incomplete shells at end: {partial}", f"末帧非完整壳层：{partial}")
        with open(config.output.cage_stat_path, encoding="utf8") as f:
            for row in csv.DictReader(f, delimiter="\t"):
                pass
        if "empty_total" in row and b:
            count = int(row["empty_total"])
            if int(row["n_guest"]):
                line(
                    f"Unmatched closed cages at end: {count}/{b} ({count/b:.2%})",
                    f"末帧未匹配选中客体的完整笼：{count}/{b}（{count/b:.2%}）",
                )
            else:
                line(
                    "Guests not selected: vacancy fraction unknown.",
                    "未选择客体，不能推断空笼率。",
                )
        flux = Path(config.output.cage_stat_path).with_name("site_flux.tsv")
        if int(row["n_guest"]) and flux.exists() and n_frames > 1:
            with flux.open(encoding="utf8") as f:
                counts = list(csv.DictReader(f, delimiter="\t"))
            entered = sum(int(r["to_closed"]) for r in counts)
            left = sum(int(r["from_closed"]) for r in counts)
            line(
                f"Guest-site entries/exits: {entered:,} / {left:,}. Sampled switches, not rate constants.",
                f"选中位点进入 / 离开完整笼：{entered:,} / {left:,} 次。含短暂波动，不是反应速率。",
            )
    heading("Initial state and nucleation evidence", "初态与成核证据")
    if config.nucleation.template_message:
        line(
            config.nucleation.template_message,
            "初态已指示存在模板，跳过自发成核判定；仍分析笼的生成与损失。详见 `05_nucleation/template_check.json`。",
        )
    elif nuc:
        if nuc.nucleated:
            t = f"{nuc.nucleation_time/1000:g} ns (frame {nuc.nucleation_frame})"
            line("Global HOP onset: " + t, "全局 HOP 持续越阈：" + t)
        else:
            line("Global HOP threshold not met.", "未达到全局 HOP 持续越阈判据。")
        line(
            f"Weighted size threshold: {nuc.effective_threshold}; not a critical size.",
            f"加权团簇大小阈值：{nuc.effective_threshold}，不是临界核尺寸。",
        )
        site = nuc.path_summary
        if site:
            core = site.get("first_recurring_core")
            if core:
                text = f"{core['type']} · {core['time_ps']/1000:g} ns · {core['window_fraction']:.1%}"
                line(
                    "First recurrent framework / support: " + text,
                    "首个高复现骨架 / 时间 / 窗口复现率：" + text,
                )
            if "frame" in site:
                xyz = ", ".join(f"{v/10:.3f}" for v in site["center_A"])
                t = f"{site['time_ps']/1000:g} ns (frame {site['frame']})"
                line(
                    f"First local growth candidate of {site['candidates']}: {t}; centre ({xyz}) nm",
                    f"共 {site['candidates']} 个增长候选（不等于独立晶核数）。首个：{t}；团簇中心 ({xyz}) nm。",
                )
                line(
                    f"{site['closed']} closed, {site['partial']} partial, {site['waters']} distinct waters.",
                    f"含 {site['closed']} 个完整笼、{site['partial']} 个非完整壳层、{site['waters']} 个不重复的水分子。",
                )
                line(
                    "Check 05_nucleation/sensitivity.tsv before interpreting timing.",
                    "请核查 `05_nucleation/sensitivity.tsv` 中前瞻时间对结论的影响。",
                )
            else:
                line(
                    "Local growth: " + site["status"], "局部增长判定：" + site["status"]
                )
            line(
                site["interpretation"],
                "此处仅做结构回溯，未通过独立发射模拟验证 50% 承诺概率。",
            )
    else:
        line("Not requested.", "未启用。")
    if phase and phase.points:
        heading("Phase tendency", "晶相倾向")
        line(
            f"{phase.dominant_phase}; {len(phase.transitions)} confirmed transitions",
            f"主导相：{phase.dominant_phase}，确认相变 {len(phase.transitions)} 次。",
        )
    from .lifetimes import sampling_summary

    sampling = sampling_summary(config)
    if sampling and sampling["runs"]:
        heading("Time resolution of closed-cage runs", "完整笼的时间分辨率")
        dt = sampling["median_dt_ps"]
        n = sampling["runs"]
        single = sampling["single_sample"]
        if dt is not None:
            line(f"Median interval: {dt:g} ps", f"实际分析帧间隔中位数：{dt:g} ps。")
        else:
            line("No usable time interval.", "时间间隔不可用，无法估计寿命。")
        line(
            f'{single}/{n} ({single/n:.1%}) single-sample runs; {sampling["boundary"]} boundary-censored.',
            f'相同笼型与骨架的连续观测段中，{single}/{n}（{single/n:.1%}）只见一帧，{sampling["boundary"]} 段触及分析边界。',
        )
        line(
            "A single detection is not a zero lifetime. See 03_tracking/closed_cage_runs.tsv for conditional bounds.",
            "单帧不代表零寿命。若无漏检且连续存在，条件区间见 `03_tracking/closed_cage_runs.tsv`；帧间事件可能完全丢失。",
        )
        for r in sampling.get("persistence", []):
            if r["steps"] == 5:
                line(
                    f"Five-sample lag: continuous {r['continuous']:.1%}, endpoints {r['intermittent']:.1%}. Fivefold thinning misses {r['miss_fraction']:.1%} of observed runs.",
                    f"间隔 5 个采样步：逐帧持续率 {r['continuous']:.1%}，两端复现率 {r['intermittent']:.1%}。若每 5 帧取 1 帧，预计漏掉当前已检测段的 {r['miss_fraction']:.1%}（平均所有起始偏移）。",
                )
        if "plan" in sampling:
            plan = sampling["plan"]
            line(
                f"Target spacing <= {plan['recommended_max_interval_ps']:g} ps: {plan['action']}",
                f"建议保存间隔不超过 {plan['recommended_max_interval_ps']:g} ps。具体方案见 `03_tracking/lifetime_sampling.json`。",
            )
    if tracker and tracker.tracks:
        heading(
            "Observed track spans (ps; includes gaps and censored tracks)",
            "观测跨度（ps，含间隙和删失记录，非真实寿命）",
        )
        line(
            "Type                       Tracks      Mean   Maximum",
            "笼型 | 轨迹数 | 平均 | 最大\n---|---:|---:|---:",
        )
        groups = defaultdict(list)
        for tr in tracker.tracks:
            groups[tr.dominant_type].append(tr.lifetime_time)
        for name, durations in sorted(groups.items(), key=lambda x: -len(x[1])):
            n = len(durations)
            avg = sum(durations) / n
            peak = max(durations)
            line(
                f"{name:26s} {n:6d} {avg:9.2f} {peak:9.2f}",
                f"{name} | {n} | {avg:.2f} | {peak:.2f}",
            )
    return "\n".join(en) + "\n", "\n".join(zh) + "\n"


class SummaryGenerator:
    """
    体系全局“一键式”结题报告生成器
    汇总分析 HOP, Cage, Tracking 和 Nucleation 的所有核心指标
    """

    def __init__(self, config: Any, outdir: str):
        self.config = config
        self.outdir = outdir
        self.report_name = "final_summary.txt"

    def generate_report(
        self,
        tracker: Optional[Any] = None,
        nucleation_res: Optional[Any] = None,
        phase_tracker: Optional[Any] = None,
        total_frames: int = 0,
        elapsed_time: float = 0.0,
    ):
        """
        核心生成逻辑
        """
        os.makedirs(self.outdir, exist_ok=True)
        save_path = os.path.join(self.outdir, self.report_name)

        en, zh = overview(
            self.config,
            nucleation_res,
            phase_tracker,
            tracker,
            total_frames,
            elapsed_time,
        )
        Path(save_path).write_text(en, encoding="utf8")
        Path(self.outdir, "summary_zh.md").write_text(zh, encoding="utf8")

        if not getattr(getattr(self.config, "runtime", None), "quiet", False):
            print(f"\n[Summary] One-click analysis report generated: {save_path}\n")


def generate_final_summary(
    config: Any,
    tracker: Optional[Any],
    nucleation_res: Optional[Any],
    phase_tracker: Optional[Any],
    total_frames: int,
    elapsed_time: float,
):
    """
    Runner 调用的统一入口
    """
    summary = SummaryGenerator(config, config.output.outdir)
    summary.generate_report(
        tracker,
        nucleation_res,
        phase_tracker,
        total_frames,
        elapsed_time,
    )
