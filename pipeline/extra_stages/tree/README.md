# 系统发育树

本项目已有工具，但 `整体流程.md` 的第 5–8 步尚无完整自动脚本。当前约定是“宜粗不宜细”：先构建低分辨率物种树，再根据文献和 WGD 点图补充核对。

树种叶标签使用物种缩写表中的全局唯一缩写，例如 `show_id=2720` 显示为 `Lcu`；
旧 `s2720` 只作为历史目录和兼容输入的内部代号。

| 工具 | 入口 |
|---|---|
| MAFFT 7.526 | `D:\ProgramFiles\bioinfo\mafft-7.526\mafft-win\mafft.bat` |
| IQ-TREE 3.1.4 | `D:\ProgramFiles\bioinfo\iqtree-3.1.4\iqtree-3.1.4-Windows\bin\iqtree3.exe` |

建议输入为单拷贝或低拷贝直系同源蛋白，经比对后修剪，再建树。不要把全部 DIAMOND 命中直接拼接成树。

```powershell
.\05_TREE\scripts\Run-Mafft.ps1 input.protein.fa output.aln.fa
.\05_TREE\scripts\Run-Iqtree.ps1 output.aln.fa -m MFP -B 1000
```

