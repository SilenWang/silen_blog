---
title: "Rewriting ggplot2 in Python: Two Months of gg4py"
categories: Coding
date: 2026-12-28 21:00:00
tags:
  - ggplot2
  - Python
  - Grammar of Graphics
  - Data Visualization
  - gg4py
  - AI Coding
---

Over the past two years my analysis stack has gradually moved to Python, except for one thing: plotting. Every time an analysis finishes, I still export the data, open an R session and write a few lines of ggplot2. The reason is simple: the grammar of graphics is what my hands know, and other libraries either have a different syntax or produce plots that don't look the same. Posts like {% post_link 用R绘制地图的笔记 [Drawing maps with R] %} and {% post_link 从ggplot图形中提取数据 [Extracting data from ggplot objects] %} all grew out of that habit.

In November I finally got tired of switching back and forth. Over two months I rewrote ggplot2 in Python and called it gg4py. It is now on PyPI (0.1.2) and can produce plots on par with ggplot2 4.0.3. This post records what I did, the pitfalls I hit and where the project stands.

<!-- more -->

## First, it is not a fork

Strictly speaking, this is not a fork. ggplot2 is an R package; modifying it still means running R. What I did was rewrite ggplot2 4.0.3's grammar and its entire rendering pipeline in Python, pinned to upstream `v4.0.3` (commit `cc1444c1`), with all 285 exports in the upstream `NAMESPACE` (counted across the eight categories) implemented at parity.

Nor is it a "wrapper". Python already has plotnine, but it sits on top of matplotlib: the syntax can be copied, yet coordinates, text layout and legends are still computed by matplotlib. I wanted the same R code to carry over and the resulting figure to match at the pixel level, which meant implementing scales, facets, gtable layout, units and font metrics myself. The core depends only on `numpy`, `contourpy` and `cbor2` — no plotting library at all. An import-whitelist gate enforces that boundary.

## Two months, how much

Some numbers first, so "a lot of work" isn't just a claim:

| Item | Count |
| --- | --- |
| Python code (`src/`) | ~93k lines |
| TypeScript (browser rendering) | ~5,400 lines |
| Test functions | 2,387 (137 files) |
| Regression cases | 549 (311 upstream snapshots + 238 R-side reference plots) |
| Upstream API coverage | 285 / 285 (all eight categories at 100%: geom, stat, scale, coord, facet, guide, position, theme) |
| Commits / merged PRs | 389 / 79 |
| Documentation | 72 files under `docs/` (index in `docs/README.md`) |

Two months sounds short because most of the code was not typed by "me" — more on that later.

## What it looks like to use

Installing and using it feels like R: one import gives you the whole `library(ggplot2)` surface:

```python
import gg4py  # ggplot, aes, every geom_*/stat_*/scale_*, from_*, ggsave

df = gg4py.from_dict({"wt": [1.9, 2.6, 3.2, 3.5, 4.1], "mpg": [31, 26, 21, 18, 15]})
p = (
    gg4py.ggplot(df, gg4py.aes(x="wt", y="mpg"))
    + gg4py.geom_point(size=2)
    + gg4py.labs(title="First plot")
)
gg4py.ggsave(p, "first-plot.png", width=6, height=4, dpi=150)
```

Data can be a dict of columns, a pandas DataFrame or an Arrow table; `ggsave` picks the device from the extension to produce PNG / SVG / PDF. Installing `gg4py[render]` also gives you a `ggsave` command, so you can render a plot from a `plot.py` directly without writing a wrapper.

Both figures below were drawn by gg4py itself. The first is a heatmap built with `geom_tile`:

![Heatmap drawn with gg4py](https://raw.githubusercontent.com/SilenWang/gg4py/main/examples/heatmap/heatmap.png)

The second is a gallery of representative plots from the 107 equivalent-writeup examples in SIL-1209:

![Gallery of 107 equivalent examples](https://raw.githubusercontent.com/SilenWang/gg4py/main/examples/sil1209/sil1209.png)

## The core: one IR, several renderers

Inside ggplot2, `ggplotGrob()` produces a tree of grobs and grid draws it. I replaced that step with an explicit IR: already-computed geometry as float32 buffers in canonical CBOR, with a version number. It may look like extra ceremony, but it is why the whole project holds together:

1. **The core and rendering are fully decoupled.** Desktop and server-side rendering use `skia-python` to produce PNG, SVG and PDF; in the browser TypeScript generates DOM SVG directly — zero wasm, zero bundler, six JS files totaling about 29 KB gzipped; the comparison pipeline reads the same IR.
2. **It can be compared byte for byte.** The same plot must produce byte-identical IR on CPython and on Pyodide (wasm) — that is a gate. Across processes and machines it must produce the same digest too; otherwise "parity" would come down to eyeballing.
3. **The browser does not reimplement layout.** The TypeScript leg only does IR → SVG: no measurement, no layout. Geometry and typesetting have exactly one implementation.

There are trade-offs. Skia's SVG device draws text as glyph outlines (`<path>`), so the output has no `<text>`: the upside is that Chinese needs no font file; the downside is that text is not selectable or searchable, so semantics in figures have to be supplied via `alt` / `aria-label`. Files are larger too — example SVGs are 129–329 KB raw and 23–42 KB after gzip, versus 45–102 KB for the same plot as PNG.

## Not accepted by eyeballing: differential testing and gates

"At parity with ggplot2" is easy to say and worthless without enforcement. So the heaviest part of this project is not drawing — it is acceptance:

- **All 311 upstream SVG snapshots are managed.** Each `expected.svg` is byte-identical to the snapshot ggplot2 4.0.3 generates itself; none was waved through because it "looks close enough".
- **Every one of the 549 cases has a reference plot.** 311 come from upstream `tests/testthat/_snaps`; the other 238 were generated by R 4.5.3 + ggplot2 4.0.3 + svglite. Both sides are rasterized by the same resvg onto the same bitmap, then compared on pixels and ink coverage. Tolerances are tiered by text load, not some arbitrary 0.05.
- **Derived artifacts must stay in sync.** The coverage table, snapshot inventory and dual-renderer parity reports are all generated; gates verify them against measured numbers — hand-editing one `pass` count turns CI red.
- **`pixi run check` = lint + tests + all gates + docs and examples gates**, 54 dependent tasks in total. That is exactly what CI runs.

This may sound like process OCD, but it has saved me several times: I thought I was just updating docs and the gate reported that a report's numbers no longer matched measurements — and sure enough, some case had quietly regressed.

## A few pitfalls worth remembering

### Font metrics must agree on both ends

The browser has no HarfBuzz (nor does Pyodide), yet the same plot must lay out identically on desktop and in the browser, or line breaks, axis label widths and legend positions all drift. So "how to measure" became a replaceable backend: HarfBuzz on desktop, a pre-generated metrics table in the browser.

The devil is in the details. `NotoColorEmoji` is a CBDT bitmap font: HarfBuzz reports a design-unit advance that differs from what Skia computes from the nearest bitmap strike by 0.048 px at 16 px. Font fallback cannot rely on CanvasKit either — it does not fall back across families, so with `Noto Sans CJK SC` as the primary family, shaping a whole string yields `.notdef` (51 of 200 test strings affected in practice). In the end the rules live in one `rules.json`, implemented on both the Python and TypeScript sides, with a test asserting that the two sides declare identical combining-character ranges. Early on each side was missing a different range, and it only stayed hidden because the corpus happened to contain just `U+200D` / `U+FE0F` — the kind of bug you never find by reading code.

### Making the same plot byte-identical across machines

Byte-level IR comparison requires that the same input compute identically on any machine. Python is not the problem; the host libm is: `sin` / `cos` / `exp` in glibc of different versions, on different CPUs or in emscripten can differ by 1 ULP for some inputs. A 1 ULP difference is usually absorbed by float32, but when a value sits right on a quantization boundary it gets amplified — in our case a 1 ULP error in `cos` was amplified through `1/cos(lat)` into `viewport.transform`, changing the IR's sha256.

The fix is inelegant but works: a gate biases `math` / `numpy` trig and exp uniformly by ±1 ULP and reruns the whole case corpus, failing if any IR digest changes. Later I found a bug in the noise gate itself: the direction depended only on the lowest bit of the seed, so "sweeping 0–3" actually covered only two equivalence classes. Gates can lie too, so this one now has a reverse self-test.

### Performance: 100k points from 810 ms to 203 ms

At first a 100k-point scatter took 810 ms end to end and 1M points took 8.4 s. Then downsampling, metrics caching and incremental recomputation were consolidated in one `perf.py`: 100k points now take 203 ms cold and 57 ms warm; 1M points take 2.18 s cold, or 514 ms with `max_points=100_000`.

One principle I insisted on: **downsampling is off by default**. ggplot2's contract is "draw as many points as you are given"; dropping points by default is a behavior change, not an optimization. `max_points` must be enabled explicitly, and when it actually drops points it emits a `DownsampleWarning` rather than doing so silently. Also, downsampling happens at draw time only — stats and scale training still see the full table, so 1M points with downsampling still pay the 2.1 s in `build_plot`. Writing down the boundary matters more than a pretty number.

## One step beyond ggplot2

Once the grammar core was stable, I started filling in things ggplot2 itself lacks but plotting commonly needs: a layout layer (`ggcore/layout/`) with 13 modules — treemap, tree, venn, pack, pairs, network, chord, sankey, edge, voronoi, textpath, label and heatmap. Layouts only compute coordinate columns and still draw with existing `geom_*`; they are pure numpy, with no scipy or networkx.

The companion redraw effort: `examples/sil1209/` holds 107 equivalent writeups that redraw plots from R Graph Gallery and SRplot in ggplot2-compatible syntax; the showcase site gg4py-gallery collects 248 plots in 52 families — 149 from R Graph Gallery and 99 from SRplot — and each detail page lets you edit the code and re-render in the browser.

Extending it follows ggplot2's habits: a custom geom / stat / scale is a Python subclass declaring `required_aes` / `default_aes`, overriding `draw()` / `compute_panel()` / `build_scale()`, then registering via `register_*()`. You never touch layout, facets, legends or gtable.

## I did not write the code

Every design decision, line of code, test and doc in this project — including verifying every number in those docs — was produced by the same model: DeepSeek. The toolchain is OpenCode, Reasonix, Codex and the Multica board; commit messages reference 209 SIL IDs, most of those tasks claimed by agents: one agent writes, another audits, and CI gates have the final say.

My job became setting direction, breaking down tasks, making calls and accepting results. Reimplementing a mature R package from scratch used to be a year or two of work for a team; reaching 0.1.2 in two months is thanks to the model and this workflow. But deciding what to build, what counts as correct and when to stop is still human work — for example "no downsampling by default", "follow upstream release tags, not `main`", "don't ship the browser editor to blog readers". The model would not decide those on its own.

For background on how I work with AI, see {% post_link 我的AI基建-DeepSeek涨价后我搭了一套不依赖它的工作环境 [My AI Infrastructure] %} and {% post_link Multica-AI原生的任务管理平台 [Multica] %}; I won't repeat it here.

## Current status and limits

- **Install**: `pip install gg4py` (core + IR) or `pip install 'gg4py[render]'` (adds PNG / SVG / PDF via skia-python + uharfbuzz). Current version 0.1.2; the wheel is about 1.1 MB. Also published on the prefix.dev `sylens` channel.
- **Platform**: Python 3.12+. The only officially supported and tested desktop rendering platform is currently Linux x86-64 (CI also runs only on `ubuntu-latest`), while the browser viewer and editor are unaffected.
- **Why Linux x86-64 only**: this is not an architecture hard-coded into the library — there is no CPU or OS check that refuses to render, and the PyPI wheels for `skia-python` / `uharfbuzz` cover macOS and Windows as well. The limit is on the engineering side: `pixi.toml` declares only `linux-64` and depends on a set of Linux-only system libraries, our self-maintained conda channel packages `skia-python` only for `linux-64`, and font metrics and reference snapshots have only been verified on Linux.
- **Versioning**: parity with ggplot2 4.0.3, tracking upstream release tags rather than `main`; the 4.1 dev branch is untouched for now, and behavior changes will go behind edition switches when we upgrade.
- **Ecosystem**: extension packages such as ggrepel, patchwork and ggpubr have no direct equivalent (composition with `|`, `/`, `wrap_plots()` and `align_scales()` is already there); write what you need with the extension API.
- **Browser editor**: Pyodide totals about 9.5 MB and takes 11.8 s cold on Fast 4G, which only suits "open it and write code" scenarios. If you use gg4py on a blog, render static SVG / PNG at build time — do not make readers download Pyodide.
- **SVG text is outlines**: no font file needed for Chinese, but text is not selectable or searchable and files are larger than the `<text>` versions (still acceptable gzipped).

## At last

From the first commit on November 1 to the 0.1.2 release on December 16: two months. Most of that time went into "how do we prove it matches ggplot2" rather than "how do we draw the plot" — the concepts of the grammar are all in books; the hard parts are 1 ULP, 0.048 px and one `pass` count that nobody wants to look at.

If you also plot in Python and have been tormented by libraries that are "almost ggplot2 but not quite", give gg4py a try: the repository is at [SilenWang/gg4py](https://github.com/SilenWang/gg4py), and the showcase at [SilenWang/gg4py-gallery](https://github.com/SilenWang/gg4py-gallery). Issues are welcome.
