# 扩增子变异分析套件 · Amplicon Variant Suite

把「扩增子测序数据 + 参考序列」自动变成「变异结果 + 可视化报告」，并附带一套**可持续扩展**的分析模块框架。

## 两个入口（重要）

本插件提供两个技能，分别对应「用」和「养」：

| 技能 | 角色 | 什么时候触发 |
|---|---|---|
| `amplicon-variant-report` | **运行入口** | 给出数据路径 + 参考序列，要求分析变异 / 碱基比例 / 聚焦区间图 / 跨样本非参考碱基频率放大图 |
| `amplicon-variant-devkit` | **维护与扩展入口（单独提供）** | 要求「给这套流程加一个新的分析功能」「看看有哪些分析模块」「改某个图 / 改脚本 / 升版本 / 同步脚本副本」 |

日常分析走第一个；想增加或维护分析功能，走第二个。

## 组件

- 2 个技能（见上），无连接器、无命令行工具，无需授权。
- 核心脚本只依赖 **Python 标准库**出图（自包含 HTML/SVG，零第三方绘图库）。
- 从 FASTQ 出发时需要 `bowtie2` 在 PATH（`bowtie2-build` + `bowtie2 --local`）；**不需要 samtools**，脚本用纯标准库解析 SAM/BAM 并自建 pileup。

## 目录结构

```
amplicon-variant-suite/
├── .codebuddy-plugin/plugin.json          插件清单（上架身份、展示名、版本）
├── ai.workbuddy/assets/icon.svg           图标
├── README.md
└── skills/
    ├── amplicon-variant-report/           运行入口
    │   ├── SKILL.md
    │   ├── references/data-contract.md    模块数据契约（新增功能必读）
    │   └── scripts/
    │       ├── pipeline.py                统一调度器（自动发现并运行模块）
    │       ├── modules.json               功能注册表（新增功能在此登记）
    │       ├── amplicon_longread.py       核心：比对 + 逐位点计数
    │       ├── amplicon_focus_report.py   核心：聚焦区间出图
    │       └── analysis_modules/
    │           ├── _template.py           新功能模板
    │           ├── 01_align_count.py      模块：比对并计数
    │           └── 02_focus_report.py     模块：聚焦报告出图
    └── amplicon-variant-devkit/           维护与扩展入口
        ├── SKILL.md
        ├── scripts/new_module.py          一条命令新建模块骨架并注册
        └── references/extend-guide.md     扩展规范与维护流程
```

## 快速使用

在 WorkBuddy 里直接说：

> 用这套流程分析 `<rawdata 目录>`，参考序列 `<参考.fasta>`，指定重点编辑位置（如 `--pos 799 --pad 21`），结果单独输出到一个新文件夹。

或命令行（插件内）：

```bash
python skills/amplicon-variant-report/scripts/pipeline.py --list
python skills/amplicon-variant-report/scripts/pipeline.py \
  --result "<结果目录>" --ref "<参考.fasta>" \
  --start 769 --end 829 --pos 799
```

## 增加一个新的分析功能（维护入口）

推荐直接对 WorkBuddy 说「用维护入口给这套流程加一个 XX 功能」，由 `amplicon-variant-devkit` 完成。等价的手动三步：

1. `python skills/amplicon-variant-devkit/scripts/new_module.py <功能名> --desc "说明"` —— 自动在 `analysis_modules/` 生成骨架并写入 `modules.json`。
2. 按 `references/data-contract.md` 实现该模块的 `run(ctx)`。
3. `pipeline.py --list` 可见、`pipeline.py --only <功能名>` 单跑验证；改完按 `extend-guide.md` 升版本并重新注册。

**调度器不需要改**：新功能 = 一个模块文件 + 注册表一行。

## 迭代与维护

- 修改插件内容后**必须提升 `plugin.json` 的 `version`**，否则更新不生效。
- 重新执行 `validate_plugin.py` 与 `register_plugin.py`（见 `plugin-creator` 流程）。
- 旧的用户级技能 `~/.workbuddy/skills/amplicon-variant-report/` 是此插件的前身，保留作兼容；正式版本以此插件为准。

## 数值口径

一切比例来自 `coverage.tsv` 的整数计数：`pct_X = X/depth*100`（A/C/G/T/N 合计 100%）；`coverage.tsv` 是无损最高精度来源，图上数值为显示层四舍五入，精确值以 TSV 为准。
