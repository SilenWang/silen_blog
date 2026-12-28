---
title: 用 Python 重写 ggplot2：gg4py 的两个月
categories: Coding
date: 2026-12-28 21:00:00
tags:
  - ggplot2
  - Python
  - 图形语法
  - 数据可视化
  - gg4py
  - AI 编程
---

这两年我的分析栈慢慢挪到了 Python，但画图这件事一直没挪过去。每次做完分析，最后还是要把数据导出来、开一个 R 会话，写几行 ggplot2。原因很简单：图形语法用顺手了，别的库要么语法不一样，要么画出来的东西不像。之前写过{% post_link 用R绘制地图的笔记 [用 R 绘制地图] %}、{% post_link 从ggplot图形中提取数据 [从 ggplot 图形里拆数据] %}这种笔记，都是在这套习惯里打转。

今年十一月，我终于不想再来回切了：花了两个月，在 Python 里把 ggplot2 重写了一遍，取名 gg4py。现在它已经发到 PyPI（0.1.2），能画出和 ggplot2 4.0.3 对等的图。这篇把这几个月做的事、踩过的坑和现在的状态记一下。

<!-- more -->

## 先说清楚：不是 fork

严格说这不是 fork。ggplot2 是 R 包，改了它还是得在 R 里跑。我做的是把 ggplot2 4.0.3 的图形语法和整条渲染管线用 Python 重写，钉住上游 `v4.0.3`（commit `cc1444c1`），上游 `NAMESPACE` 按八类统计的 285 个导出全部对等实现。

“重写”也不是“封装”。Python 里早就有 plotnine，但它建在 matplotlib 上：语法可以照着抄，最终怎么算坐标、怎么排字、怎么生成图例，还是 matplotlib 那一套。我要的是同一份 R 代码搬过来，画出来的图能对标到像素，所以标度、分面、gtable 布局、单位换算、字体度量都得自己算。内核只依赖 `numpy`、`contourpy`、`cbor2` 三个包，不依赖任何绘图库——这条边界由一道 import 白名单门禁守着。

## 两个月，做了多少

先摆数字，省得空口说“工程量很大”：

| 项目 | 数量 |
| --- | --- |
| Python 代码（`src/`） | 约 9.3 万行 |
| TypeScript（浏览器渲染） | 约 5,400 行 |
| 测试函数 | 2,387 个（137 个文件） |
| 回归 case | 549 个（311 份上游快照 + 238 张 R 侧参考图） |
| 上游 API 覆盖率 | 285 / 285（geom、stat、scale、coord、facet、guide、position、theme 八类全部 100%） |
| 提交 / 合并 PR | 389 次 / 79 个 |
| 文档 | 72 篇（`docs/` 下，索引在 `docs/README.md`） |

两个月听起来短，是因为大部分代码不是“我”敲的——这件事后面单说。

## 用起来长什么样

安装和 R 里几乎一样，一条 import 就是整套 `library(ggplot2)` 的公开面：

```python
import gg4py  # ggplot、aes、全部 geom_*/stat_*/scale_*、from_*、ggsave

df = gg4py.from_dict({"wt": [1.9, 2.6, 3.2, 3.5, 4.1], "mpg": [31, 26, 21, 18, 15]})
p = (
    gg4py.ggplot(df, gg4py.aes(x="wt", y="mpg"))
    + gg4py.geom_point(size=2)
    + gg4py.labs(title="第一张图")
)
gg4py.ggsave(p, "first-plot.png", width=6, height=4, dpi=150)
```

数据可以是 dict of columns、pandas DataFrame 或 Arrow 表；`ggsave` 按后缀选设备，出 PNG / SVG / PDF。装 `gg4py[render]` 之后还多一个 `ggsave` 命令，可以直接把某个 `plot.py` 里的图渲染出来，不用再写 wrapper。

下面两张图都是用 gg4py 自己画的。第一张是 `geom_tile` 铺的热图：

![用 gg4py 画的热图](https://raw.githubusercontent.com/SilenWang/gg4py/main/examples/heatmap/heatmap.png)

第二张是 SIL-1209 那批等价写法的合集，107 个例子里的代表图拼成一张画廊：

![107 例等价写法拼成的画廊](https://raw.githubusercontent.com/SilenWang/gg4py/main/examples/sil1209/sil1209.png)

## 核心：一份 IR，多个渲染器

ggplot2 内部是 `ggplotGrob()` 产出一棵 grob 树，再交给 grid 画。我把这一步换成了一个显式的 IR：已经算好的几何，float32 缓冲 + canonical CBOR，带版本号。看起来是多此一举，实际是整个项目能立住的原因：

1. **内核和渲染彻底解耦**。桌面/服务端用 `skia-python` 出 PNG、SVG、PDF；浏览器里用 TypeScript 直接生成 DOM SVG——零 wasm、无打包器，6 个 JS 文件 gzip 后约 29 KB；对拍流水线也读同一份 IR。
2. **可以逐字节比较**。同一张图在 CPython 和 Pyodide（wasm）上产出的 IR 必须逐字节相同，这是一道门禁。跨进程、跨机器也要同一摘要，否则“对等”就只能靠肉眼。
3. **浏览器不用重写布局**。TS 那条腿只做 IR → SVG，不做测量、不做布局，几何和排版永远只有一份实现。

有得也有失。Skia 的 SVG 设备把文字画成字形轮廓 `<path>`，产物里没有 `<text>`：好处是中文不依赖任何字体文件，坏处是文字不可选中、不可搜索，图里的信息要靠 `alt` / `aria-label` 补。体积也大一些——示例 SVG 原始 129–329 KB，gzip 后 23–42 KB；同一张图的 PNG 是 45–102 KB。

## 不靠肉眼验收：对拍与门禁

“和 ggplot2 对等”这种话很容易说，落不了地就是自嗨。所以这个项目里最重的部分不是画图，是验收：

- **311 份上游 SVG 快照全部纳管**。`expected.svg` 与 ggplot2 4.0.3 自己生成的快照逐字节相同，没有一份靠“看着差不多”放行。
- **549 个 case 都有参考图**。311 份来自上游 `tests/testthat/_snaps`，另外 238 张由 R 4.5.3 + ggplot2 4.0.3 + svglite 生成；两边都用 resvg 栅格化到同一张位图上，再比像素和墨量。容差按文字负载分档，不是随手写一个 0.05。
- **生成物必须同源**。覆盖率表、快照清单、双渲染器对拍报告都是生成物，门禁会核对它们与实测数字是否一致——手改一个 pass 数就红。
- **`pixi run check` = lint + 测试 + 全部门禁 + 文档与示例门禁**，一共 54 个依赖任务。CI 跑的就是它。

这套东西听起来像流程洁癖，但它救过很多次命：有几次我以为只是文档更新，结果门禁报出“报告里的数字和实测不同源”，回头一查，是某条 case 悄悄退化了。

## 几个印象深的坑

### 字体度量，两端必须一致

浏览器端没有 HarfBuzz（Pyodide 里也不带），但同一张图在桌面和浏览器里排版必须一样，否则换行、轴标签宽度、图例位置全都会漂。所以“怎么量”被抽成了可替换后端：桌面用 HarfBuzz，浏览器用一份预生成的度量表。

坑在细节里。`NotoColorEmoji` 是 CBDT 位图字体，HarfBuzz 报的设计单位 advance 和 Skia 按最近位图 strike 算出来的差 0.048 px @16 px；字体回退也不能指望 CanvasKit——它不跨字族回退，主字族是 `Noto Sans CJK SC` 时整串按主字族排会得到 `.notdef`，200 条语料里有 51 条受影响。最后规则收在一份 `rules.json` 里，Python 与 TS 两端各自实现，再用测试校验两端的粘着码点区间逐字一致。早期两端各缺一段，只因为语料里恰好只有 `U+200D` / `U+FE0F` 才没暴露——这种 bug 靠读代码是发现不了的。

### 让同一张图跨机器逐字节相同

IR 要做逐字节比较，就得保证同一个输入在哪台机器上算出来都一样。问题不在 Python，在宿主 libm：glibc 版本、CPU、emscripten 的 `sin` / `cos` / `exp` 在个别输入上会差 1 ULP。1 ULP 通常被 float32 吸收，但值恰好贴着量化网格时就会被放大——实际例子是 `cos` 的 1 ULP 经 `1/cos(lat)` 放大进 `viewport.transform`，最终让 IR 的 sha256 变了。

解决方式不优雅但有效：写一道门禁，把 `math` / `numpy` 的三角与指数函数整体偏 ±1 ULP，再把全量 case 重跑一遍，任何一条 IR 摘要变化就红。后来还发现“噪声门禁”自己有个 bug：方向只取决于 seed 的最低位，所谓“扫 0–3”实际只覆盖两个等价类——门禁也会骗人，所以又给它配了一个反向自检。

### 性能：10 万点从 810 ms 到 203 ms

一开始 10 万点散点的端到端是 810 ms，100 万点 8.4 s。后来把降采样、度量缓存、增量重算三件事收口在一个 `perf.py` 里：10 万点 cold 203 ms、warm 57 ms；100 万点 cold 2.18 s，开 `max_points=100_000` 降到 514 ms。

有个口径上的坚持：**降采样默认关闭**。ggplot2 的口径是“给多少点画多少点”，默认丢点是行为改变，不是优化。`max_points` 必须显式打开，真触发了会发 `DownsampleWarning`，不静默。另外降采样只发生在绘制期，stat 和标度训练仍按全表走，所以 100 万点开了降采样也省不掉 `build_plot` 的那 2.1 s——边界写清楚，比数字好看重要。

## 比 ggplot2 多走了一步

语法内核稳了之后，开始补 ggplot2 本体没有、但实际画图很常用的东西：一个布局层（`ggcore/layout/`），13 个模块——treemap、tree、venn、pack、pairs、network、chord、sankey、edge、voronoi、textpath、label、heatmap。布局只负责算坐标列，画仍然交给现有 `geom_*`；纯 numpy 实现，不引入 scipy、networkx。

配套的重画工程：`examples/sil1209/` 收了 107 例等价写法，把 R Graph Gallery 和 SRplot 上的图用 ggplot2 兼容的语法重画一遍；展示站 gg4py-gallery 收录 248 张图、52 个图族，其中 149 张来自 R Graph Gallery、99 张来自 SRplot，每张都能在详情页改代码、在浏览器里重新渲染。

扩展方式也按 ggplot2 的习惯来：自定义 geom / stat / scale 就是写一个 Python 子类，声明 `required_aes` / `default_aes`，覆写 `draw()` / `compute_panel()` / `build_scale()`，再 `register_*()` 登记。布局、分面、图例、gtable 都不用自己碰。

## 写代码的不是我

这个项目里所有设计、代码、测试和文档——包括文档里每个数字的核对——都是同一个模型产出的：DeepSeek。工具链是 OpenCode、Reasonix、Codex 和 Multica 看板；提交信息里引用过的 SIL 编号有 209 个，大部分任务由 agent 认领，一个 agent 写，另一个 agent 审计，CI 门禁最后把关。

我的工作变成了定方向、拆任务、拍板和验收。以前说“从零复刻一个成熟的 R 包”是一个团队一两年的活，现在两个月能做到 0.1.2，靠的是模型和这套流程。但决定做什么、怎么算做对、哪里该停，还是人的事——比如“不默认降采样”、“只跟上游 release 不跟 main”、“不把浏览器编辑器塞进博客读者页面”，这些都不是模型自己会做主的。

与 AI 工作方式相关的背景，之前写过{% post_link 我的AI基建-DeepSeek涨价后我搭了一套不依赖它的工作环境 [我的 AI 基建] %}和{% post_link Multica-AI原生的任务管理平台 [Multica] %}，这里不重复。

## 现在的状态和限制

- **安装**：`pip install gg4py`（内核 + IR）或 `pip install 'gg4py[render]'`（加 PNG / SVG / PDF，依赖 skia-python + uharfbuzz）。当前版本 0.1.2，wheel 约 1.1 MB。也发了 prefix.dev 的 `sylens` 频道。
- **平台**：Python 3.12+。目前官方支持并实测过的桌面渲染平台只有 Linux x86-64（CI 也只在 `ubuntu-latest` 上跑），浏览器查看器和编辑器不受影响。
- **为什么只有 Linux x86-64**：不是库本身写死了架构——代码里没有按 CPU 或系统拒绝出图的逻辑，PyPI 上 `skia-python` / `uharfbuzz` 的 wheel 也覆盖 macOS 与 Windows。限制在工程侧：`pixi.toml` 只声明了 `linux-64` 且依赖一组 Linux 专属系统库，自维护的 conda 频道里 `skia-python` 只打了 `linux-64`，字体度量与参考快照也只在 Linux 上验证过。
- **版本策略**：语法按 ggplot2 4.0.3 对等实现，只跟上游 release tag、不跟 `main`；4.1 的开发版先不动，升级时把行为变化放进 edition 开关。
- **生态**：ggrepel、patchwork、ggpubr 这类扩展包没有直接对应（`|`、`/`、`wrap_plots()`、`align_scales()` 这些组合能力已经做了），需要的话用扩展 API 自己写。
- **浏览器编辑器**：Pyodide 总载荷约 9.5 MB、Fast 4G 冷启动 11.8 s，只适合“打开写代码”的场景。如果把 gg4py 用在博客里，应该在构建期出静态 SVG / PNG，别让读者下载 Pyodide。
- **SVG 文字是轮廓**：中文不依赖字体文件，但不可选中、不可搜索，体积也比 `<text>` 版本大（gzip 后仍可接受）。

## 最后

从 11 月 1 日第一次提交，到 12 月 16 日 0.1.2 发版，两个月。中间大部分时间花在“怎么证明它和 ggplot2 一样”上，而不是“怎么把图画出来”——图形语法的概念书里都有，难的是 1 ULP、0.048 px、一个 pass 数这些没人愿意看的地方。

如果你也在 Python 里画图，又被“像 ggplot2 但又不完全是”折磨过，可以试试 gg4py：仓库在 [SilenWang/gg4py](https://github.com/SilenWang/gg4py)，展示站在 [SilenWang/gg4py-gallery](https://github.com/SilenWang/gg4py-gallery)。有问题欢迎提 issue。
