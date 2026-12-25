# 变更说明 · amplicon-variant-suite 1.0.2

日期：2026-12-25
范围：关注位点跨样本汇总页（`focus/index.html`）、`SKILL.md` 数值口径说明、插件版本与全量副本同步
对应前次变更记录：本地分析报告目录下的 `CHANGELOG_2026-12-22.md`（不随发布包分发）

---

## 1. 背景与问题

原「__POS__ 位点各碱基比例 · 跨样本堆叠」图用 0–100% 堆叠柱展示关注位点（如 799）的 A/C/G/T/N 占比，存在两个硬伤：

1. **小占比不可见**：在参考碱基占比接近 100% 的场景中，非参考碱基常仅 0.03%–0.56% 量级。按 0–100% 尺度，0.1% ≈ 0.3 px，原代码还用 `Math.max(0.4, h)` 画假高度，视觉上等于不存在。
2. **极易误读**：数值标注阈值 `v >= 4` 导致满屏 `99.8` / `100.0`，读起来像"编辑效率 99.8%"，实际含义恰好相反——几乎没发生编辑。

根因：用展示"组成占比"的图形表达 0–0.6% 量级的低频突变频率，量纲不匹配。

## 2. 方案 D：整体小图 + 放大主图 + 背景线

| 区块 | 内容 | 目的 |
|---|---|---|
| ① 整体构成（0–100%） | 矮化构成条，参考碱基弱化灰，不标数值 | 保留"参考碱基 >99%"的整体印象，不作读数依据 |
| ② 非参考碱基频率放大主图 | 排除参考碱基，只画 A/C/T/N；y 轴自适应；分组细柱；全部数值标注；0 值空心圈；0.10% 背景虚线 | 真实分辨 0.03% 量级信号并给出噪声参照 |
| ③ 逐样本数值明细表 | 2 位小数全量数值，悬停 4 位精度 + read 数，蓝色 Σ 为非参考合计 | 精确核对，不依赖视觉估读 |

关键实现点：

- **放大轴自适应**：`STEPS=[0.02,0.05,0.1,0.2,0.5,1,2,5,10,20,50]`，取使刻度 ≤5 格的最小步长；示例场景 `MAXV=0.56%` → `YMAX=0.80%`（`STEP=0.2`），约原尺度 **125 倍**。
- **零值显式化**：未检出碱基在基线画空心圈 ○（tooltip 标"0（未检出）"），表格以 `—` 灰显。
- **柱高真实**：不做最小高度放大；0.03% 在 0.80% 满轴下约 7 px，按比例映射。
- **文字不遮挡**：背景线数值只标 y 轴刻度，说明文字进图例与图下注释。
- **两图口径显式声明**：顶部 `axisNote` 写明参考碱基占比、放大倍数与"两图读数口径不同"。

## 3. 背景线 `NOISE = 0.10%` 的依据与边界

- 公式来源是单 read 占比 `1 / depth × 100%` 取代表性深度 **depth = 1000×**，得 `0.1%`；同时与 Illumina 常见单碱基替换错误率（约 0.05%–0.2%，Q30≈0.1%）同量级，用作测序/比对噪声的粗略参照。
- **局限**：0.10% 是全局固定经验值，不是逐样本统计阈值。若样本 depth 从数百倍到数千倍，单 read 占比可相差数倍。因此该线仅作**量级提示**，低于或接近它的信号不能据此判定为编辑事件。
- 更严谨的可选口径：① 逐样本 `100/depth %`；② 用未编辑对照（如 UN）实测非参考频率作经验背景；③ 对 `count` 做二项检验或相对对照做 Fisher 精确检验。

## 4. `coverage.tsv` 中 `count` 与 `depth` 的定义

每行对应参考序列上一个 1-based 坐标，列为 `chrom pos ref depth A C G T N del ins`。坐标是**参考序列坐标**，不是 read 内部位置（单条 Illumina read 通常仅 ~150 nt）。

- `depth`：比对后覆盖该参考位点的 read 总条数，等于 `A+C+G+T+N`。
- `count`（如 `T=20`）：对每条覆盖该位点的 read，取它比对到该参考位点那一格测得的碱基（A/C/G/T/N），数出测得该碱基的 read 条数。例：`chr1 100 G 1000 0 0 998 2 0` → 1000 条覆盖参考第 100 位，998 条测得 G、2 条测得 T，T 频率 `2/1000×100% = 0.20%`（格式示意，非真实数据）。
- `del`/`ins` 单独统计，不进入五种碱基分母；双端 R1/R2 若都覆盖同一位点且未合并会各计一次，具体去重口径由上游计数脚本决定。

## 5. 修改文件清单

| 文件 | 改动 |
|---|---|
| `scripts/amplicon_focus_report.py` | 重写 `INDEX_HTML` 模板：标题口径、`.legend/.sw/.z/.dash/.cap/.axisnote/table.dt` 样式（修复原 `.legend span` 误命中色块错位）、`#axisNote/#overviewBox/#stackBox/#noiseNote/#tableBox`、`overview()`/`renderStack()`/`renderTable()`；数据侧 `main()` 与 `stack` 收集逻辑未改 |
| `skills/amplicon-variant-report/SKILL.md` | 版本升至 `1.0.2`；description / 什么时候用 / Output 更新为方案 D 口径；「数值口径、计数定义与背景线」新增 `count`/`depth` 参考坐标对齐定义、0.10% 背景线推导与局限、更严谨口径建议；新增变更记录 |
| `.codebuddy-plugin/plugin.json` | `1.0.0` → `1.0.2` |
| `.codebuddy-plugin/marketplace.json`、`dist/marketplace.json` | `1.0.0` → `1.0.2` |
| `index.html` | 页面版本 `1.0.0` → `1.0.2` |
| `dist/amplicon-marketplace.zip`、`amplicon-marketplace.zip` | 按新内容重打，与源目录一致 |
| `scripts/pipeline.py`、`analysis_modules/01_align_count.py`、`02_focus_report.py` | 将已验证运行版（1.0.1）的默认值唯一来源 `pipeline.DEFAULTS`、`ctx.defaults` 传参与缺失参数校验同步回发布源；`--pos` 帮助文案改为新图口径 |
| `README.md`、`modules.json`、`02_focus_report.py`、`amplicon_focus_report.py` 文案 | 统一 CLI `--help`、`--list` 与文档口径：「跨样本堆叠图」→「跨样本非参考碱基频率放大图」 |
| `skills/amplicon-variant-report/`（3 份本地副本） | 全量同步脚本与 `SKILL.md`，避免重装回退到旧版 |

## 6. 回归验证

- Python 语法与模板占位符检查通过，`INDEX_HTML` 占位符与 `main()` 的 `replace` 一一对应。
- 无头 Chrome 渲染：4 个 SVG、61 个柱、48 个未检出空心圈、明细表 17 行，无残留 `__XX__` 占位符。
- 数值核对：放大轴刻度、零值空心圈、明细表数值与 `DATA` 一致；真实样本数据不随发布包分发。
- 边界：`YMAX` 随 `MAXV` 自适应（≤5 格）；`NOISE > YMAX` 时不画背景线，仅保留图例说明。
- 副本一致性：用户级 skills 目录、marketplace 目录、cache 目录与源仓库 MD5 对齐。

---

## 7. 1.1.0 追加变更（2026-12-25）

| 文件 | 改动 |
|---|---|
| `scripts/amplicon_focus_report.py` | 去掉「格内显示数值」复选框，热图格内默认显示 1 位小数数值（`CW` 20→26）；新增 `CONFIG_PAD=21`、`CONFIG_CLUSTER_GAP=42`、`parse_positions()`（单点/逗号多点/`a-b` 连续段）、`cluster_positions()`；`--start/--end` 默认改为按 `--pos±pad` 推导，新增 `--pad`/`--cluster-gap`，`--pos` 改字符串；输出打印与注释统一为「非参考碱基频率放大图」口径 |
| `scripts/pipeline.py` | `DEFAULTS` 改 `start/end=None, pos="799", pad=21, cluster_gap=42`；`KNOWN` 与 argparse 增补 `pad`/`cluster_gap`，`--pos` 改字符串；日志显示重点位置与区间推导方式 |
| `scripts/analysis_modules/02_focus_report.py` | 透传 `--pos/--pad/--cluster-gap`，`start/end` 为 None 时不传、由核心脚本推导 |
| `SKILL.md` | 版本升至 `1.1.0`；新增「聚焦步骤：先向用户确认重点编辑位置与聚焦区间（必做）」（三选项 + 连续编辑/独立位点对照表 + 参数透传链）；示例命令改 `--pos 799 --pad 21`；变更记录补 1.1.0 |
| 全部脚本、文档与发布包 | 移除本机私有路径与真实样本统计数值，改为通用占位符与格式示意，防止用户数据随公开仓库分发 |

验证：`--pos 799 --pad 21` 推导区间 778–820（43 个位点），17 份样本报告与 TSV 全量生成；聚类用例（单点、连续段、多簇）通过；全部 Python 语法与四处副本 MD5 一致。多簇「分节出图」已于 1.1.1 实现，见 §9。

## 8. 仓库发布与示例规范（2026-12-25）

- 全量审计确认仓库中**从未包含任何测序数据或分析报告文件**（无 FASTQ/SAM/BAM/coverage.tsv/FASTA/HTML 报告），仅含源码与文档；示例、默认配置与发布包统一采用通用占位符。
- 正式市场源统一为 **`CHROYON/amplicon-marketplace`**（public，默认分支 main，单提交），可直接作为 GitHub 市场源添加。

## 9. 1.1.1：多编辑簇分节出图（2026-12-25）

- `scripts/amplicon_focus_report.py`：未显式给 `--start/--end` 且 `--pos` 检测到多个独立编辑簇时，按簇分节出图——每簇窗口独立生成 `<sample>.focus.c{k}.html/.tsv`（各自独立的碱基热图、indel 折线、逐位点明细），每样本生成簇导航页 `<sample>.focus.html`（含各簇区间、关注位点、参考碱基与 mapping/QC 条），并保留并集总表 `<sample>.focus.tsv`。
- `index.html` 新增 `__CLUSTER_NOTE__`：多簇时列出各簇与分节区间，并注明跨样本放大图以主关注位点为准；单簇时不显示。
- 显式 `--start/--end` 与单簇场景行为保持不变；输出打印统一为「非参考碱基频率放大图」口径。
- `SKILL.md` 升 1.1.1，更新独立位点对照表与变更记录；plugin/marketplace 版本同步升 1.1.1。

验证：多簇 `--pos 100,120,50 --pad 21` 得到 2 个独立簇，17 份分节导航 + 34 份分节报告 + 17 份并集 TSV + 34 份分节 TSV，无残留占位符；显式区间透传与单簇 43 位点回归均通过。

## 10. 1.1.2：发布前合规自检与示例规范（2026-12-25）

- 新增 `tools/privacy_check.py`：零第三方依赖，扫描疑似私有路径、样本编号形态及数据文件扩展名，命中即以退出码 1 阻断发布。
- `SKILL.md` 新增「数据与隐私边界（发布/维护必查）」：明确脚本零网络上传、仅写本地结果目录；`CONFIG_*` 默认值仅作占位、禁止填真实路径；文档示例禁止出现真实数据与私有路径；发布前必须跑 `python tools/privacy_check.py .`。
- 默认配置统一采用通用占位路径；plugin/marketplace/SKILL 版本同步升 1.1.2。

## 11. 隐私自检通用化（2026-12-25）

- `tools/privacy_check.py` 重写：移除脚本内嵌的全部真实项目/样本/计数/占比/多位点/机构与私有盘字面量，只保留通用结构规则（同时匹配反斜杠/正斜杠的本机绝对路径、用户主目录路径、样本编号形态、数据与分析文件后缀）。
- 新增本地签名机制：`--hash "<标识>"` 生成 SHA-256、`--sign-from <仓库外明文清单>` 批量生成 `.privacy_signatures.json`（已 gitignore，不分发），`--rules` 可指定其它规则文件；自检同时支持哈希签名与自定义正则。
- `.gitignore` 补本地签名文件、Python 缓存与测序数据/结果后缀的防御性忽略规则。
- 新通用规则检出 devkit 文档中残留的本机安装路径与项目脚本目录（`PKG`/`PLUGIN`/脚本副本示例，含正斜杠写法），共 10 处，已统一改为通用占位符并同步到本地插件副本；`SKILL.md` 补充本地签名用法。

## 12. 仓库治理 P1（2026-12-25）

- 新增根 `README.md`（安装市场源、CLI 示例、数值口径、隐私边界、版本维护）与 `LICENSE`（MIT）；GitHub 设置 8 个 topics、homepage 指向 README、关闭 wiki。
- 新增 `tools/check_versions.py`（零依赖，以 `plugin.json` 为权威核对 5 处版本号）与 `.github/workflows/ci.yml`：push / PR 自动跑隐私自检、Python 编译与版本一致性；首次运行成功。
- 本地历史收敛为单提交后推送，随后启用 main 分支保护：线性历史、1 人审批、必需状态检查 `validate`、禁止 force push 与删除分支（管理员不强制约束，保留维护空间）。
- 发布 `v1.1.2` Release：附变更摘要与源码包 `amplicon-marketplace-v1.1.2.zip`（26 个源码/文档文件，隐私自检与版本一致性均通过，无数据文件）。
