# 分析模块数据契约

新增分析功能前先读本文件。`pipeline.py` 通过文件路径加载模块，不要求继承基类，只要遵守下面的约定。

## 1. 模块文件

- 位置：`scripts/analysis_modules/NN_<功能名>.py`（`NN_` 两位序号便于排序）。
- 以 `_` 开头的文件（如 `_template.py`、`__init__.py`）**不会**被执行。
- 未在 `scripts/modules.json` 登记的文件会被 `pipeline.py` **自动发现**并追加到末尾执行；登记只是为了控制顺序、启停和说明文字。

## 2. 必须提供的元数据与接口

```python
NAME = "my_analysis"        # 唯一 id，与 --only 匹配
DESC = "一句话说明"          # 显示在 --list 与运行日志
NEEDS = ["result", "ref"]   # 依赖的 ctx 键；缺任一键时 pipeline 打印 [SKIP] 跳过

def run(ctx):
    ...
    return {"ok": True, "outputs": [...], "message": "..."}
```

`run(ctx)` 是唯一入口。返回值：

| 键 | 类型 | 说明 |
|---|---|---|
| `ok` | bool | 是否成功；False 计入失败数 |
| `outputs` | list[str] | 本次生成的文件/目录路径，pipeline 会逐条打印 |
| `message` | str | 一行结果说明 |

抛异常会被 pipeline 捕获为 `[FAIL]`，默认停止后续模块（`--keep-going` 可继续）。

## 3. ctx 字段（pipeline 注入）

| 键 | 来源 | 说明 |
|---|---|---|
| `script_dir` | 自动 | `scripts/` 绝对路径，用来定位核心脚本 |
| `result` | `--result` | 结果目录：`coverage.tsv` 所在，比对模块的输出、出图模块的输入 |
| `ref` | `--ref` | 参考序列 FASTA 绝对路径 |
| `fq` | `--fq` | FASTQ 目录/文件/glob；**给了才执行比对** |
| `fq2` | `--fq2` | 双端 R2（仅单样本模式） |
| `aln` | `--aln` | 已有 SAM/BAM，跳过 FASTQ 比对 |
| `start` / `end` / `pos` | `--start/--end/--pos` | 聚焦区间与关注位点，int，默认 769/829/799 |
| `outdir` | `--outdir` | 报告输出目录，默认 `<result>/focus` |
| `platform` | `--platform` | 默认 `illumina` |
| `qc` | `--qc` | 质控参数串 |
| `threads` | `--threads` | 默认 4 |
| `extra` | `--set KEY=VALUE` | 自定义键值。**新模块的特有参数一律从这里取** |

`--set` 里若键名属于已知顶层键（`result ref fq fq2 aln start end pos outdir platform qc threads`）则覆盖顶层，否则进 `extra`。例如 `--set min_vaf=0.02` → `ctx["extra"]["min_vaf"] == "0.02"`（字符串，模块内自行转型）。

## 4. 调用核心脚本

模块通常用 `subprocess` 调用同目录脚本，用 `sys.executable` 保证同一解释器：

```python
import os, subprocess, sys
script = os.path.join(ctx["script_dir"], "amplicon_focus_report.py")
subprocess.run([sys.executable, script, "--result", ctx["result"], "--ref", ctx["ref"]], check=True)
```

现有核心脚本：

| 脚本 | 作用 |
|---|---|
| `amplicon_longread.py` | 比对 + 逐位点计数，产出 `<result>/<sample>/<sample>.coverage.tsv`、`variants.tsv/.vcf` 等 |
| `amplicon_focus_report.py` | 读 `coverage.tsv` + FASTA，产出 `<outdir>/` 的热图、indel 折线、堆叠图、TSV |

## 5. 数据口径（务必遵守，避免与其它图对不上）

- 一切比例来自 `coverage.tsv` 的**整数计数**：`pct_X = X/depth*100`，X∈A/C/G/T/N，合计 100%。
- `pct_del` / `pct_ins` 单独算，不参与合计。
- `coverage.tsv` 是无损最高精度来源；图上数值为显示层四舍五入，精确值以 TSV 为准。
- `variantFrq.txt` 里参考碱基恒置 0（兼容旧 awk），**不是**完整 A/C/G/T 比例；要用 `coverage.tsv`。
- 坐标是 **1-based 含端点**。
- 样本按名称末尾数字自然排序（1,2,…,25 而非字典序）。

## 6. 新增模块检查清单

1. 从 `_template.py` 复制，改名 `NN_<功能名>.py`，填 `NAME` / `DESC` / `NEEDS`。
2. 实现 `run(ctx)`，自定义参数只从 `ctx["extra"]` 取。
3. `python scripts/pipeline.py --list` 能看到；`--only <NAME>` 单跑验证。
4. 需要固定顺序/说明时，在 `modules.json` 追加一条。
5. 改完按 `amplicon-variant-devkit` 的 `extend-guide.md` 升版本并重新注册插件。

## 7. 约束

- 只用 Python 标准库（本机无 numpy/matplotlib/R），出图用自包含 HTML/SVG。
- 不要把结果写进插件目录：插件安装目录 `${PLUGIN_ROOT}` 只读，输出一律写到 `ctx["result"]` / `ctx["outdir"]` 指向的用户目录。
- 高风险写入/删除操作需先向用户确认。
