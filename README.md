# mo-207565 · 连续素数差分的部分研究记录

**适用范围**　从 2 起算，逐项核对 1 至 4096 阶中的所有正起点，另用独立证书检查三个离散的三连负起点。本文没有解决普遍问题。附录中的历史日志与待核查线索不计入已验证范围。

**Scope**　This package checks returns to positivity for positive starting orders through 4,096, using consecutive primes from 2. A separate certificate excludes three specified negative triples. It supplies no all-orders proof or counterexample. The historical reports and unverified research leads in the appendices are outside the reproducible results.

AI 参与推导、代码编写、整理与复核。本文不主张首创或正式同行评审。AI assisted with the derivations, code, editing and verification.

## 离线复现 / Offline reproduction

使用 Python 3.8 或更新版本，实际测试版本为 3.12.16。仅需标准库。解压后在这份 README 所在目录运行两条命令，无需安装依赖或连接网络。

Run both commands from the directory containing this README after extraction. Python 3.8+ with the standard library suffices. No network, external data files or local configuration are needed.

~~~bash
python3 -B replay.py
python3 -B certificate.py --full
~~~

程序只向终端打印结果。完整核验请保留 `--full`，否则第二个程序只检查已给定记录的算术后果及误差预算。

## 文件 / Contents

| 文件 | 内容 |
|---|---|
| `prime-differences.md` | 主文、英文摘要、历史摘要和待核查附录 / Research note |
| `replay.py` | 逐层差分、直接二项和、平移起点与人工例 / Exact checks |
| `certificate.py` | 三窗口完整核验，数据与常数内置 / Full certificate and constants |
| `CERTIFICATE.md` | 绝对秩、可见区间、误差与插值 / Certificate derivation |
| `README.md` | 运行方式和结果说明 / This guide |

Markdown 数学公式使用美元符号分隔，建议用支持 LaTeX 公式的阅读器查看。

## 预期输出 / Expected output

两条命令均应正常退出。第一条的关键输出如下。计数依次为三步内无正项，以及第 1、2、3 步首次转正。

~~~text
k=1..4096, d through 4099, positive starts: 2044 [0, 13, 2009, 22]
First +-- at k=45: d[k:k+4]=[1719175862255, -1706793290447, -1232280135879, 14158061546729], N=47, h=23, lower=5571596700925
Shifted start: [59167, 59183, 59197, 59207, 59209] [16, -2, -2, -2]
~~~

三个对照例的最大误差依次为 `2/59`、`2/139`、`2/1019`，最后一行应为 `PASS`。

第二条的完整预期输出如下。三个位置都是三连负的疑似起点。The three indices refer to the first order of a putative negative triple.

~~~text
  t=-6: raw receipt in [-28044288891273,-28044288891272] / 10^12
  t=-3: raw receipt in [-28009412633930,-28009412633929] / 10^12
  t=+6: raw receipt in [-27910306022481,-27910306022480] / 10^12
  n=19,612,073: S=28, D=-48 incompatible mod 8
  n=19,612,074: S=28, D=-48 incompatible mod 8
  n=19,612,075: S=28, D=-48 incompatible mod 8
Verified: no triple-negative start at 19,612,073, 19,612,074, or 19,612,075.
~~~
