# Plant Genome WGDI Pipeline Skill

植物基因组注释规范化、WGDI 四件套生成、物种内 DIAMOND、点图、共线性和
可选 Ks 的 Codex Skill。

本仓库把整理后的扁平代码封装为一个自包含技能：

```text
skills/plant-genome-wgdi-pipeline/
├── SKILL.md
├── agents/openai.yaml
├── src/pgci_preprocess/
├── scripts/
├── references/
├── resources/
├── tools/
├── bin/
├── compat/
└── tests/
```

## 安装

```powershell
git clone https://github.com/HXC-code/plant-genome-preprocess-skill.git

Copy-Item `
  .\plant-genome-preprocess-skill\skills\plant-genome-wgdi-pipeline `
  "$HOME\.codex\skills\plant-genome-wgdi-pipeline" `
  -Recurse
```

安装 Python 依赖：

```powershell
cd "$HOME\.codex\skills\plant-genome-wgdi-pipeline"
python -m pip install -e ".[gbff]"
```

## 调用

```text
Use $plant-genome-wgdi-pipeline to audit D:\lab-task inputs, build validated WGDI bundles, and run synteny analysis.
```

技能入口是
[`skills/plant-genome-wgdi-pipeline/SKILL.md`](skills/plant-genome-wgdi-pipeline/SKILL.md)。

## 范围

- 审计原始下载和文件角色。
- 生成并验证 `<Abbr>.pep/.cds/.new.gff/.lens`。
- 运行物种内 DIAMOND、点图、共线性块和可选 Ks。
- 提供旧命令兼容入口。

本次更新直接提交到 `main`，不改动既有版本标签。
