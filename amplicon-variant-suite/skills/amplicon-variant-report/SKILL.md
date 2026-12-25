---
name: amplicon-variant-report
description: 对扩增子（amplicon）测序数据做端到端变异分析与可视化出图。当用户提供测序数据路径（FASTQ 目录/文件，或已有比对结果 SAM/BAM/coverage.tsv）和参考序列 FASTA，要求变异检测、逐位点碱基比例、聚焦区间的碱基热图、indel 折线图、指定关注位点的跨样本非参考碱基频率放大图（含整体构成条、测序背景线与数值明细表），或说"用同样的方法分析另一批数据""结果单独输出到一个新文件夹"时使用。适合 PE/扩增子编辑效率评估这类"rawdata 加 reference 到变异/碱基比例报告"的重复分析。只负责运行分析；要增加或维护新的分析功能请用 amplicon-variant-devkit 技能。
version: 1.1.2
display_name: 扩增子变异分析
display_name_en: Amplicon Variant Report
description_zh: 扩增子测序数据与参考序列 FASTA 自动完成比对 逐位点计数 变异检测及聚焦区间可视化报告
description_en: End-to-end amplicon variant analysis and visualization from raw FASTQ reads and a reference FASTA
---

# Amplicon Variant Report（运行入口）

把「扩增子测序数据 + 参考序列」自动变成「变异结果 + 可视化报告」。流程由 `scripts/pipeline.py` 统一调度，按 `scripts/modules.json` 与 `scripts/analysis_modules/` 自动发现模块并顺序执行。

模块接口与数据口径见 `references/data-contract.md`（**修改或新增功能前必读**）。

## 什么时候用

- 用户给出一批扩增子测序数据（`rawdata/` 下的 `.fastq`/`.fq`/`.fastq.gz`）和一条参考序列 FASTA，要求分析变异或碱基比例。
- 用户要给某个坐标区间（如 `769-829`）做逐位点碱基热图、indel 折线图，或给某个关注位点（如 `799`）做跨样本非参考碱基频率对比图。
- 用户已有跑好的 `coverage.tsv`，只想重新出图（不给 `--fq`，比对模块会自动跳过）。
- 用户说"对另一批数据做同样的分析，结果单独输出到新文件夹"。

## 先看有哪些分析模块

```bash
python scripts/pipeline.py --list
```

## 聚焦步骤：先向用户确认重点编辑位置与聚焦区间（必做）

运行到 `focus_report`（或用户要求"聚焦某个编辑位点"）时，**先提供选项并让用户确认下面三件事，再出图**；不要直接套用默认值就跑完。

1. **重点编辑位置 `--pos`**：可以是一个 bp（如 `799`）、一段连续区间（如 `795-805`）、或多个位点（如 `100,120,50`）。用户不确定时，可先从 `coverage.tsv` 扫 indel/非参考碱基热点给出候选（如本次热点 818–819、800、806）。
2. **中心窗口半径 `--pad`**：默认 **21 bp**（重点位置前后各 21 bp）。用户可改。
3. **连续段合并阈值 `--cluster-gap`**：默认 **42 bp**（= 2×pad）。相邻编辑位点间距 ≤ 此值判为「同一段连续编辑」，合并成一张连续热图；间距 > 此值判为「多个独立编辑位点」，各自成簇。

给用户提供选项时，把这两种情形区分清楚：

| 情形 | 输入示例 | 结果 |
|---|---|---|
| 单个位点 / 一段连续编辑（位点相近） | `799` 或 `795-805` | 一张连续热图，区间 = 位点簇首尾各外扩 `pad`，簇内每个编辑位点标 ★/金框 |
| 多个相距较远的独立编辑位点 | `100,120,50` | 按 `cluster-gap` 自动聚类，每簇一个聚焦区间并**按簇分节出图**：每样本生成分节导航页 + 各簇独立 `.focus.c{k}.html/.tsv`（热图/indel/明细），另保留并集总表 `.focus.tsv`；跨样本放大图以主关注位点为准。显式给 `--start/--end` 时仍按单区间出图 |

- 区间也可由 `--start/--end` 显式指定并覆盖推导；坐标一律 **1-based 含端点**。
- 参数透传链：`pipeline.py`（`--pos/--pad/--cluster-gap`，默认值在 `DEFAULTS`）→ `analysis_modules/02_focus_report.py` → `amplicon_focus_report.py`。
- 主关注位点（★ / 金色整列框 / 跨样本放大图）取 `--pos` 列表中的第一个位点。

## 标准工作流

### 一键运行（推荐）

```bash
python scripts/pipeline.py \
  --result "<结果目录>" \
  --ref "<参考.fasta>" \
  --pos 799 --pad 21
```

- `--pos` 为中心编辑位置，`--pad` 为前后窗口半径；区间自动推导为 `pos-pad ~ pos+pad`（如 799±21 → 778–820）。也可用 `--start/--end` 显式覆盖。
- 只给 `--result` + `--ref`：跳过比对，直接对已有 `coverage.tsv` 出图，报告写到 `<result>/focus`。
- 从 FASTQ 开始（新增 `--fq`）：先跑 `align_count` 模块产出 `coverage.tsv`，再跑 `focus_report` 出图。

```bash
python scripts/pipeline.py \
  --fq "<rawdata目录 或 文件 或 glob>" \
  --result "<新结果目录>" \
  --ref "<参考.fasta>" \
  --platform illumina \
  --qc "min_len=150,mapq=20,bq=10,aln_frac=0.5,softclip=0.5" \
  --threads 4 \
  --pos 799 --pad 21
```

- `--outdir` 可单独指定报告目录（默认 `<result>/focus`）；不同批次务必换 `--result`，实现结果隔离。
- `--only <模块id>` 只跑指定模块；`--set KEY=VALUE` 给新模块传自定义参数；`--keep-going` 让失败不中断。
- 双端单样本加 `--fq2`；已有比对结果用 `--aln` 跳过 FASTQ 比对。
- 区间/位点按用户指定改；坐标是 **1-based 含端点**；区间优先由 `--pos/--pad` 推导。

### 也可直接跑核心脚本（PyCharm 里 Run）

两个脚本顶部有 `CONFIG_*` 默认值（指向本机旧数据），**给其它数据用时必须显式传命令行参数覆盖**：

```bash
# 步骤 1：比对并逐位点计数
python scripts/amplicon_longread.py --ref "<参考.fasta>" --fq "<rawdata目录>" \
  --outdir "<结果目录>" --platform illumina \
  --qc "min_len=150,mapq=20,bq=10,aln_frac=0.5,softclip=0.5" --threads 4

# 步骤 2：聚焦区间出图（以 799 为中心前后各 21bp）
python scripts/amplicon_focus_report.py --result "<结果目录>" --ref "<参考.fasta>" \
  --pos 799 --pad 21 --outdir "<结果目录>/focus"
```

## 依赖与前提

- 从 FASTQ 出发需要 `bowtie2` 在 PATH（建索引 `bowtie2-build --offrate 0`，比对 `bowtie2 --local`）。
- **不需要 samtools**：脚本用纯标准库解析 SAM/BAM 并自建 pileup，不产出排序 BAM；如需交付 IGV 的 `.bam`/`.bai` 另装 samtools。
- 绘图只用 Python 标准库，产出自包含 HTML/SVG，零第三方绘图库。
- 平台按数据类型选 `illumina` / `ont` / `pb` / `hifi`；扩增子短读固定 `illumina` 并依赖 bowtie2 的 `--local` 软裁剪（脚本已内置）。

## Output

`<result>/focus/` 下：

- `index.html`：**入口文件，优先打开**。关注位点的跨样本三段式汇总：① 0–100% 矮化整体构成条（不标数值，仅作整体印象）；② 非参考碱基频率放大主图（y 轴自适应到 0–0.8% 量级，分组细柱 + 全部数值标注 + 0 值空心圈 + 0.10% 测序/比对背景参考虚线，柱高为真实比例不做最小高度放大）；③ 逐样本数值明细表（2 位小数，悬停 4 位精度与 read 数）。附各样本聚焦报告导航。
- `<sample>.focus.html`：每样本自包含报告——合并式红蓝发散热图（顶部 reference 标注行、坐标+碱基、关注位点 ★ 与金色整列框、底部色标条、**格内默认显示占比数值**）、indel 折线图（del%/ins%，点标数值）、逐位点明细表、mapping/QC 参数条。
- `<sample>.focus.tsv`：区间内逐位点比例表，4 位小数。
- 另 `<result>/<sample>/` 下有 `coverage.tsv`（整数原始计数）、`variants.tsv/.vcf`、`stats.txt`、`report.html`、SVG 图等。

## 数值口径、计数定义与背景线（重要，避免误判"被处理"）

### `coverage.tsv` 的 `count` 与 `depth` 指什么

每行对应**参考序列上的一个 1-based 坐标**，列为 `chrom pos ref depth A C G T N del ins`。坐标是参考序列坐标，不是 read 内部的第几个碱基（单条 Illumina read 通常仅 ~150 nt）。

- `depth`：把所有 read 比对到参考序列后，**覆盖到该参考位点的 read 总条数**，等于 `A+C+G+T+N`。
- `count`（如 `T=20`）：对上述每一条覆盖该位点的 read，取它**比对到该参考位点的那个碱基位置**上测出的字母（A/C/G/T/N），数出测得该碱基的 read 条数。例如 `chr1 100 G 1000 0 0 998 2 0` 表示 1000 条 read 覆盖参考第 100 位，其中 998 条在该对齐点测得 G（与参考一致）、2 条测得 T，故 T 频率 `2/1000×100% = 0.20%`（格式示意，非真实数据）。
- `del`/`ins`：同一位置单独统计的缺失/插入事件条数，**不计入五种碱基分母**。双端测序若 R1/R2 都覆盖同一位点且未先合并，会各计一次；具体去重口径由上游比对/计数脚本决定。
- 一切比例来自这些整数计数：`pct_X = X/depth*100`（X∈A,C,G,T,N，合计 100%）；`pct_del/pct_ins` 单独算，不参与合计。`coverage.tsv` 是无损整数原始计数，是最高精度来源。

### 跨样本汇总页的 0.10% 背景线为什么这么算

- 代码常量 `NOISE = 0.1`（%），含义是 `1 / depth × 100%` 在 **depth = 1000×** 时的取值：单条 read 在参考位点上测出一个非参考碱基，所对应的频率下限。它同时与 Illumina 常见单碱基替换错误率（约 0.05%–0.2%，Q30≈0.1%）同量级，因此可作测序/比对噪声的粗略参照。
- **局限（必须如实说明）**：0.10% 是全局固定的经验代表值，不是从本批样本统计出来的判定阈值。若样本 depth 从数百倍跨到数千倍，单 read 占比可相差数倍（如 500× 为 0.20%，3000× 约为 0.033%）。所以这条线只作**量级提示**，低于或接近它的信号不能据此判定为编辑事件。
- 需要更严谨的统计口径时可升级为：① 按样本自适应的 `100/depth %` 单 read 线；② 用未编辑对照（如 UN）的实测非参考频率作经验背景；③ 对 `count` 做二项检验或相对对照做 Fisher 精确检验，只将显著高于背景者判为编辑。
- 主图 y 轴按非参考碱基最大值 `MAXV` 从 `STEPS` 自适应取步长（约 5 格），并注明相对 0–100% 原尺度的放大倍数；0 值画空心圈；柱高是真实占比映射，**不做最小高度放大**。整体构成条保留 0–100% 原尺度但矮化且不标数值，两图读数口径不同，避免把参考碱基 99.x% 误读成编辑效率。

### 其它精度约定

- 聚焦汇总主图与明细表默认 2 位小数，悬停 tooltip 与 `*.focus.tsv` 保留完整 4 位；热图格内数值为显示层四舍五入。**需要精确值读 TSV，不要从图上读**。
- `variantFrq.txt` 为兼容旧 awk，参考碱基恒置 0，不是完整 A/C/G/T 比例。
- 热图参考碱基格加边框表示"以 reference 为参照"；关注位点在参考行、热图、明细表中均以 ★ 标出。

## 数据与隐私边界（发布/维护必查）

- 本技能所有脚本只做本地文件读写，**不含任何网络上传或自动提交逻辑**；运行时生成的 `focus/*.html`、`*.focus.tsv`、`coverage.tsv`、`variants.*` 等报告只写入用户指定的结果目录，不会自动离开本机。
- 脚本顶部的 `CONFIG_*` 默认值仅为无参运行占位，**禁止填入真实数据路径、样本名、项目编号或参考序列文件名**；换数据一律通过命令行参数覆盖。
- `SKILL.md`、`README.md`、`CHANGELOG.md`、示例代码与测试注释中**禁止出现真实样本名、真实计数/深度/占比、真实多位点组合或本机私有路径**；示例一律用通用占位符或虚构坐标。
- 发布或同步插件副本前，在仓库根目录运行 `python tools/privacy_check.py .`；只要退出码非 0 就阻断提交与打包。真实分析结果目录不要放进公开仓库。
- 自检脚本自身不含任何项目特定字面量；项目专属敏感标识用 `python tools/privacy_check.py --hash "<标识>"` 生成 SHA-256 签名，或用 `--sign-from <仓库外明文清单>` 批量写入本地 `.privacy_signatures.json`（已 gitignore，不随仓库分发）；自检默认读取该文件，也可用 `--rules` 指定其它路径。

## Notes

- 样本按自然排序（提取名称末尾数字），保证 x 轴是 1..N 而非字典序；汇总页 x 轴标题按实际编号动态生成。
- 区间/位点若超出参考长度或不在区间内，脚本会报错或提示；先确认坐标体系。
- Windows 路径用引号包住含空格/中文的路径；`--ref` 和 `--result` 用绝对路径最稳。
- 数据量过低的样本（reads 数百、depth<5）结果统计可靠性差，交付时提示用户留意。
- **增加新的分析功能、改脚本、升版本、同步脚本副本，请用 `amplicon-variant-devkit` 技能**，不要在本技能里硬编码新流程。

## 变更记录

- **1.0.2**：跨样本汇总页由「0–100% 堆叠柱」重画为「整体构成条 + 非参考碱基频率放大主图 + 数值明细表」，新增 0.10% 背景参考线、自适应放大轴、0 值空心圈；明确 `count`/`depth` 的参考坐标对齐定义与背景线计算依据及局限；同步升级插件版本号。
- **1.1.0**：① 热图格内默认显示占比数值，去掉「格内显示数值」复选框；② 新增 `--pad`（默认 21）由 `--pos` 自动推导聚焦区间（pos±pad），区间缩短到重点编辑位置前后各 21bp；③ `--pos` 支持单点/逗号分隔多点/`a-b` 连续段，新增 `--cluster-gap`（默认 42）按间距区分「一段连续编辑」与「多个独立编辑位点」；④ SKILL.md 新增「聚焦步骤先向用户确认编辑位置与区间」的选项流程；参数由 pipeline → 02_focus_report → 核心脚本透传，默认值统一在 `DEFAULTS`。
- **1.1.1**：实现多编辑簇「分节出图」——未显式给 `--start/--end` 且检测到多个独立编辑簇时，每簇按其窗口独立渲染 `.focus.c{k}.html/.tsv`，每样本生成簇导航页 `.focus.html` 并保留并集总表 `.focus.tsv`；跨样本汇总页列出簇信息与分节区间说明；输出打印统一为「非参考碱基频率放大图」口径。
- **1.1.2**：新增 `tools/privacy_check.py` 发布前合规自检脚本并固化「数据与隐私边界」约定；默认配置、示例与发布包统一采用通用占位符，不含真实数据或本机路径。
