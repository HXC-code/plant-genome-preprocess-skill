# BLAST / DIAMOND

DIAMOND 和 BLAST 脚本位于 `D:\lab-task\02_PREPROCESS\wgdi_pipeline`，因为比对结果需要与同一预处理工作区中的 `Auto_pep` 和 `Auto_wgdi` 对接。

## 已验证版本

| 工具 | 版本 | 入口 |
|---|---|---|
| DIAMOND | 2.2.8 | `D:\ProgramFiles\bioinfo\bin\diamond.exe` |
| BLAST+ | 2.17.0 | `D:\ProgramFiles\bioinfo\bin` |
| Linux DIAMOND | 2.2.8 | WSL `/usr/local/bin/diamond` |

## 常用入口

```powershell
.\03_BLAST\scripts\Run-Diamond.ps1 -Wsl -Threads 8
.\03_BLAST\scripts\Run-Blast.ps1 -Threads 8
```

先使用 `-DryRun` 查看计划。全物种全对全比较成本很高，正式运行前应先用 `folder_list.txt` 限定比较集合。

