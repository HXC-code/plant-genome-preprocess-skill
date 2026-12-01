# WSL 与 Linux DIAMOND

## 当前环境

- WSL：2.7.8
- 默认发行版：Ubuntu 26.04 LTS
- WSL 版本：2
- Linux 内核：6.18.33.1-microsoft-standard-WSL2
- Linux DIAMOND：官方 2.2.8，路径 `/usr/local/bin/diamond`
- `/usr/bin/diamond` 仍保留 APT 的 2.1.14，作为备用

## 验证

在普通 Windows PowerShell 中：

```powershell
wsl --status
wsl --list --verbose
wsl -d Ubuntu -- /usr/local/bin/diamond version
```

真实数据测试：

```powershell
.\run_wsl_diamond.ps1 -Distro Ubuntu -Threads 8 -TestOnly
```

如果从桌面 HXC 仓库检查另一个数据工作区：

```powershell
.\run_wsl_diamond.ps1 -Distro Ubuntu -Threads 4 `
  -ProjectRoot D:\lab-task\02_PREPROCESS\wgdi_pipeline -TestOnly
```

测试结果位于 `wsl_diamond_test/`。已验证：

- 符号缩写为 `Gur`（show_id 2228）和 `Ggl`（show_id 2224）
- 成功创建 `Gur` protein DIAMOND 数据库
- 成功使用 `Ggl` protein 查询
- 输出 93,744 行
- 每行 12 列，可直接供 WGDI 使用

## 运行完整 DIAMOND 阶段

```powershell
.\run_wsl_diamond.ps1 -Distro Ubuntu -Threads 8
```

该入口会在 WSL 内执行 `1run_diamond.sh`，并把结果写回当前项目夹具的 `Auto_pep/`。

## WGDI 兼容入口

项目中的 `bin/wgdi` 使用 `pced` Python 环境加载项目内 `vendor/wgdi`。这样可以避开 `bioinfo_win` 中损坏的 Matplotlib，并包含以下修复：

- Pandas 3 字符串 ID 拼接
- Ks 断点续算多写一列
- 只读取标准 6 列 Ks 结果
- block-Ks 的 `tandem` 字符串布尔值正确解析
- 生成配置默认 `tandem = false`；wrapper 末尾 `-r`/`--remove-tandem` 可在运行时强制
  去除串联重复区块（上游 `-r <config>` 的保留率语义不变）

`run_all_pipeline.ps1` 已自动将 `bin/` 加入 PATH；手工脚本也可以先执行：

```bash
export PATH="/c/Users/27563/Desktop/HXC-Project-pre-address/bin:$PATH"
wgdi --version
```

## 权限说明

WSL 服务和 Ubuntu 本身正常。Codex 的隔离执行账户无法直接访问当前 Windows 用户的 WSL 注册信息，因此由 Codex 调用时需要宿主权限批准；普通 Windows 用户在自己的 PowerShell 中直接运行上述命令不需要这个额外步骤。
