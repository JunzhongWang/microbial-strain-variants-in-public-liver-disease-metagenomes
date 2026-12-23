# M3 试跑 · AWS 控制台操作清单（10 个 Qin 样本，GT-Pro 全流程）

预计耗时 **6–10 小时**（大部分是下载和去宿主），费用 **约 $5–7**。全程只需点鼠标 + 粘贴一次脚本。

---

## 0. 先确认额度（30 秒，避免白忙）

EC2 控制台 → 左侧最下方 **Limits**（旧版叫 Limits / 新版在 Service Quotas）→ 搜 `Standard`
看 **Running On-Demand Standard instances** 的额度：

- **≥ 16 vCPU** → 直接进第 1 步
- **= 5 vCPU（新账号常见）** → 先点 Request increase 要 **32 vCPU**（一般几分钟到几小时自动批），或临时改用 `c6i.xlarge`（4 vCPU，时间约 2 倍、费用相近）

---

## 1. 创建实例

右上角区域选择 **US East (N. Virginia) us-east-1**（SRA 数据在 AWS 美东，下载免流量费、最快）。

| 项目 | 填什么 |
|---|---|
| **Name** | `m3-snv-trial` |
| **AMI** | Ubuntu Server 24.04 LTS (HVM), SSD Volume Type —— 64-bit (x86) |
| **Instance type** | `c6i.4xlarge`（16 vCPU / 32 GB） |
| **Key pair** | 选已有，或 Create new key pair（名字随意，如 `m3-trial-key`，.pem 会自动下载，留着备用） |
| **Network settings** | 默认 VPC；勾 **Auto-assign public IP: Enable** |
| **Security group** | SSH 来源选 **My IP**（不要选 Anywhere） |
| **Storage** | 根卷改成 **250 GiB，gp3**（默认 8 GiB 不够） |

---

## 2. 粘贴引导脚本（关键一步）

展开页面底部 **Advanced details** → 拉到最下面 **User data** 输入框 →

把 `aws_trial_userdata.sh` 的**全部内容**（从第一行 `#!/bin/bash` 到最后一行 `shutdown -h +180`）粘贴进去。

> 这个脚本开机后会自动完成：装工具 → 编译 GT-Pro → 下载 14 GB 数据库 + hg38 索引 → 下载 10 个 Qin 样本 → fastp 质控 → 去宿主 → GT-Pro 分型 → 生成汇总表。跑到最后会自动在 3 小时后关机（防忘关计费）。

---

## 3. 启动并看进度

点 **Launch instance** → 等 State 变成 **Running**（约 1 分钟）。

看进度（浏览器里就能做，不用装任何软件）：
1. 选中实例 → 右上 **Connect** → 选 **EC2 Instance Connect** → **Connect**（会打开一个网页终端）
2. 输入：`tail -f /var/log/m3trial.log`

正常会依次看到：
```
=== M3 TRIAL START ===
=== build GT-Pro ===
=== download GT-Pro DB (~14GB) ===
=== download hg38 index ===
=== prefetch 10 Qin runs ===
=== GT-Pro optimize ===
=== START ERR526291 ===      ← 单样本管线开始
...
=== ALL DONE — 结果在 /opt/m3/results/summary.tsv ===
```

---

## 4. 取结果

看到 `ALL DONE` 后，在同一个网页终端里输入：

```
cat /opt/m3/results/summary.tsv
```

把输出复制给我即可（十来行表格）。这张表决定下一步：
- `pct_covered`（有位点的比例）、`mean_depth_covered`（覆盖位点平均深度）、`n_species`（检出的物种数）
- 我的判断标准：**每样本覆盖位点 ≥ 5 万、平均深度 ≥ 5×、物种 ≥ 80** → 全量推进；低于此则调 GT-Pro 参数或换深度更高的队列

---

## 5. 关机（必做，否则一直计费）

取到结果后：选中实例 → **Instance state** → **Stop instance**（**不要选 Terminate**，Terminate 会删盘，结果就没了）。

脚本本身也会在完成后 3 小时自动关机兜底。等全量跑完确认不需要了，再 Terminate。

---

## 费用账本

| 项目 | 单价 | 用量 | 小计 |
|---|---|---|---|
| c6i.4xlarge 按需 | $0.68/h | 约 8 h | ≈ $5.4 |
| EBS gp3 250 GB | $0.08/GB·月 | 8 h | ≈ $0.2 |
| SRA 数据下载（AWS 内） | 免费 | 18 GB | $0 |
| **合计** | | | **≈ $5–7** |

> 想更省：Instance type 里搜 `c6i.4xlarge` 后勾 **Spot** 可省约 60%，但 spot 可能被回收——脚本没做断点续传，试跑不建议用。

---

## 常见问题

| 报错 | 原因 | 处理 |
|---|---|---|
| `VcpuLimitExceeded` | vCPU 额度不足 | 回第 0 步申请提额，或改用 c6i.xlarge |
| `InsufficientInstanceCapacity` | 该可用区库存不足 | 换一个 Subnet（Availability Zone）重试 |
| 实例 Running 但日志不动，卡在 `download GT-Pro DB` | CZ Biohub 源慢 | 等 10–20 分钟；仍不动就 `curl -I` 测网络，或告诉我换镜像 |
| `GT-Pro 编译失败` | 缺 g++ | 脚本已装 build-essential；如实失败把日志发我 |
| `prefetch` 报 `sra-tools` 错误 | 版本差异 | 在终端手动跑 `prefetch ERR526291` 看报错，发我 |

---

## 一句话版本

区域选 us-east-1 → 起一台 **c6i.4xlarge + Ubuntu 24.04 + 250 GB gp3** → Advanced details 里把脚本全文粘进 User data → Launch → 用网页终端 `tail -f` 看进度 → 完成后 `cat summary.tsv` 发我 → Stop 实例。
