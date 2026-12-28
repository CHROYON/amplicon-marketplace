# Amplicon Marketplace · 扩增子变异分析套件市场源

一个可添加到 Agent 客户端的插件市场源，提供端到端扩增子测序变异分析与可视化能力。当前版本 **1.1.2**。

## 包含内容

| 插件 | 说明 |
|---|---|
| `amplicon-variant-suite` | 扩增子变异分析套件，含 2 个技能、无连接器、无 CLI、无需授权 |

| 技能 | 角色 |
|---|---|
| `amplicon-variant-report` | 运行入口：比对、逐位点计数、变异检测、聚焦区间可视化 |
| `amplicon-variant-devkit` | 维护与扩展入口：新增分析模块、改脚本、升版本、同步副本 |

核心脚本只依赖 Python 标准库出图（自包含 HTML/SVG）；从 FASTQ 出发需要 `bowtie2` 在 PATH，不需要 samtools。详见 [`amplicon-variant-suite/README.md`](amplicon-variant-suite/README.md)。

## 添加市场源

正式市场源：**[`CHROYON/amplicon-marketplace`](https://github.com/CHROYON/amplicon-marketplace)**（public，默认分支 `main`）。

在插件管理里添加市场源时填入：

```
CHROYON/amplicon-marketplace
```

不带 `https://`，客户端才会记为 `source_type=github`。仓库根目录的 `.codebuddy-plugin/marketplace.json` 为市场清单，插件目录 `amplicon-variant-suite/` 与其同级，符合目录型市场源结构。

## 快速使用

在 WorkBuddy 里直接说：

> 用这套流程分析 `<rawdata 目录>`，参考序列 `<参考.fasta>`，指定重点编辑位置（如 `--pos 799 --pad 21`），结果单独输出到一个新文件夹。

命令行（插件内）：

```bash
python amplicon-variant-suite/skills/amplicon-variant-report/scripts/pipeline.py --list
python amplicon-variant-suite/skills/amplicon-variant-report/scripts/pipeline.py \
  --result "<结果目录>" --ref "<参考.fasta>" --pos 799 --pad 21
```

`--pos` 支持单点、逗号分隔多点与 `a-b` 连续段；未显式给 `--start/--end` 时按 `pos±pad` 推导聚焦区间，多独立编辑簇会按簇分节出图。

## 数值口径（避免误读）

- `coverage.tsv` 每行对应参考序列一个 **1-based** 坐标；`depth = A+C+G+T+N` 是覆盖该位点的 read 条数；`count` 是这些 read 在该对齐点测出对应碱基的条数；`del`/`ins` 单独统计，不进入碱基分母。
- `pct_X = X/depth*100`。精确值以 TSV 为准，图上数值为显示层四舍五入。
- 跨样本汇总页的 `NOISE = 0.10%` 是 `1/depth×100%` 在 depth=1000× 时的量级提示，与 Illumina 常见单碱基替换错误率同量级；它是全局经验值，不是逐样本判定阈值。

## 数据与隐私边界

- 所有脚本只做本地文件读写，**不含网络上传或自动提交逻辑**；报告只写入用户指定的结果目录。
- 示例、默认配置与文档统一使用通用占位符，禁止出现真实样本名、项目编号、真实计数/占比或本机私有路径。
- 项目专属敏感标识可用 `python tools/privacy_check.py --hash "<标识>"` 生成 SHA-256 签名，或用 `--sign-from <仓库外明文清单>` 批量写入本地 `.privacy_signatures.json`（已 gitignore，不分发）。
- 发布或同步副本前运行：

```bash
python tools/privacy_check.py .
python tools/check_versions.py
```

CI 会在 push / PR 上自动执行隐私检查、Python 语法编译与版本号一致性校验。

## 版本与维护

修改插件内容后必须提升 `amplicon-variant-suite/.codebuddy-plugin/plugin.json` 的 `version`，否则客户端更新不生效；同步更新 `.codebuddy-plugin/marketplace.json`、`dist/marketplace.json`、技能 `SKILL.md` 与 `index.html` 中的版本号。变更记录见 [CHANGELOG.md](CHANGELOG.md)，扩展规范见 `amplicon-variant-suite/skills/amplicon-variant-devkit/references/extend-guide.md`。

## 跨 agent 接入（MCP）

同一套分析能力的 MCP 接入层在独立仓库 [CHROYON/amplicon-mcp](https://github.com/CHROYON/amplicon-mcp)，可让 WorkBuddy、Claude、Cursor、Cline、Codex、DSH、豆包工作台共用。当前 0.1.0 提供 `print-config` 客户端配置生成器（7 客户端 × stdio / 本地 loopback HTTP），MCP server 本体属后续里程碑。两个仓库版本各自独立演进。

## License

[MIT](LICENSE) © 2026 CHROYON
