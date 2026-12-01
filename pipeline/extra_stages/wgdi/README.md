# WGDI

已跑通的 WGDI 工作区位于 `D:\lab-task\02_PREPROCESS\wgdi_pipeline`。`03_BLAST` 与 `04_WGDI` 使用同一工作区，避免比对文件、WGDI 配置和结果散落到不同副本。

| 内容 | 路径 |
|---|---|
| WGDI 包装入口 | `02_PREPROCESS\wgdi_pipeline\bin\wgdi` |
| 项目内 WGDI 源码 | `02_PREPROCESS\wgdi_pipeline\vendor\wgdi` |
| 原始脚本仓库 | `04_WGDI\source_repo` |
| 共线性结果 | `02_PREPROCESS\wgdi_pipeline\Auto_wgdi` |
| E2E 报告 | `10_VALIDATION\E2E_REPORT.md` |

已验证的完整结果：

- `s2224_s2224`：共线性、Ks、区块统计、对应区块和 3 张 WGD/Ks 图完整。
- `s2228_s2228`：共线性、Ks、区块统计、对应区块和 3 张 WGD/Ks 图完整。
- 两个跨物种方向完成点图和共线性，Ks 尚未全量完成。

```powershell
.\04_WGDI\scripts\Run-Wgdi.ps1 --version
```

运行大型比较时，共线性建议单任务 8 进程，Ks 串行；不要同时启动多个高内存任务。

