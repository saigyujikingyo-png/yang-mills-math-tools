# 同一条 Wilson 行的系数筛选与开放路径检验

在普通周期 \(SU(2)\) Wilson 格 \(4^3\times12\)、\(\beta=574797/250000\) 上，冻结全空间混合裸读者 \(D_1\)、\(n=b=t_0=s=1\)、\(K=3/2,z=1/4\)。用正热转移核的五次多项式给出同一个未归一目标的新上端 **\(L\le24.770443330\)**。原空间归一是体积乘两个全片平均场的配对，含全部 64 个相对位移。相邻幅度的 16 段 Bernstein 证书曾给 \(24.844211188\)。本次两数共用相同的真实 Wilson 幅度支付，均按九位小数向上舍入。[冻结的读者和目标](handoff_20261202_liu_yang.md) · [相邻幅度和逐行原始分数](ward_overlap_attack/adjacent.json)

## 一个有理反例与一个全区间证书

按 \(W(2),\dots,W(6)\) 排序，\(L\) 的系数为 \((3,-30,83,-88,32)/12\)。对同一宽一格的自伴源块，\(W(1)=\operatorname{Tr}(A^2T^{10})/Z\) 是相邻配对。写 \(x\in(0,1]\) 为一对热跃迁的转移本征值比。在 \(W(2)\) 的正向支归一中令 \(N(x)=\sum_{k=2}^6 c_k(x^{k-2}+x^{10-k})\)。则相对于 \(W(1)\) 的双弧比是 \(r(x)=xN(x)/(1+x^{10})\)。端点 \(r(0)=0\) 由连续延拓得到。两边积分的正权相同。[热迹、支架和两弧公式](overlap_midcircle_bound.md)

**错误命题。** 所有正热跃迁都满足 \(L\le W(1)/33\)。取 \(x=23/32\)，单个双能级热配对即给

\[
r(23/32)=\frac{35373648745656}{1167326418056273},\qquad
r(23/32)-\frac1{33}
=\frac{3990550375}{38521771795857009}>0 .
\]

同一个见证也排除了单凭热核正性推出 \(L\le0\)。其对象是允许的正热谱。实际 Wilson 耦合固定后的谱权另受原作用约束。

**通过的系数。** 取 \(\alpha=1/33+1/2000000=2000033/66000000\)。利用两个方向的热支，对 \(v=(1-x)^2/x\ge0\) 有 \(r(x)=n(v)/d(v)\)，其中

\[
\begin{aligned}
n(v)&=11v/6-37v^2/12-v^3/2+v^4/4,\\
d(v)&=2+25v+50v^2+35v^3+10v^4+v^5.
\end{aligned}
\]

令 \(Q=\alpha d-n=\sum_{j=0}^5q_jv^j\)。\(q_2>0\)，且 \(q_3,q_4,q_5>0\)，故 \(Q(v)-q_2v^2\) 在整个正半轴上凸。取 \(t=31/280\) 并在 \(t\) 作切线，得 \(Q(v)\ge Q(t)+Q'(t)(v-t)+q_2(v-t)^2\)。余量为

\[
4q_2Q(t)-Q'(t)^2=\frac{98466188237131423655604719}{134343306510336000000000000000000}>0.
\]

因此 \(L\le\alpha W(1)\)。用原来 156 个双面轨道的有理 \(W(1)\) 上端支付即可。混合 \(D_1\) 的幅度上端向上舍入为 \(817.411142591\)。作为另一项独立验算，冻结其余参数、使用纯 \(E_1\) 的自身有理 \(W(1)\) 上端，得到 \(L_{E_1}\le8.256814444\)，先前数值为 \(8.281403730\)。两通道各自的乘法均使用档案分数。[156 个轨道的原链接证书](ward_overlap_attack/adjacent_face_certificates.json.gz)

## 同一混合目标的验证成本

| 方法 | 实际使用与排除的证据 | \(D_1\) 的有理上端，向上舍入 |
|---|---|---:|
| 单迹外字消元 | 5,540 个目标字，扩展至 422,080 个。43,720 条原链接方程与 11,427 条连接路迹等式，得到 841 条独立内行，较直接投影增加 203 条 | 7125.923479287 |
| 扩充八个内字 | 多出一条含 \(\beta\) 的独立动力等式。固定逐环半径后，已有上端的精确改变量为零 | 7125.923479287 |
| 九个热矩与环投影 | 7,616 个字，1,370 条内行，另用九条非负、七条二差、四条非平凡镜像等式。再用双弧和 \(W(2)\) 支付 | 204.327554962 |
| 上一项加开放路径反射 | 加 296 条有理线性切面。旧见证的 66 个非零字中，42 个违反某个 \(2\times2\) Gram 子式。新旧对偶上端的有理差为零 | 204.327554962 |
| 相邻 \(W(1)\) 双弧核 | 原 16 段有理 Bernstein 检验，另付 156 个双面轨道的幅度 | 24.844211188 |
| 同一 \(W(1)\) 上的系数检验 | 一个五次式、四个高阶系数符号、一个切点余量，复用同一 156 个轨道 | **24.770443330** |

开放路径检验提供了标量核无法判断的约束。原混合见证的环 275120 在一对同端点路径间给出非零非对角元，而其对角环 269000 恰取零。该 Gram 行列式为严格负数，任取另一对角元都无法修复。这个见证和上面的 \(x=23/32\) 分别用于检验环坐标的可实现性、单热核的通用常数。[单迹投影证书](ward_overlap_attack/indirect_certificate.json.gz) · [八环扩展](ward_overlap_attack/indirect_dynamic.json) · [九个热矩的联合证书](ward_overlap_attack/indirect_thermal_certificate.json.gz) · [开放路径证书](ward_overlap_attack/path_gram_certificate.json.gz)

本机重新读取两通道原始环压缩证书，9,881,850 字节，解压及解析约 1.80 秒。只对混合通道逐一验算 55,147 条原始等式及 841 条投影、两套对偶上端，耗时约 0.48 秒。复用已确定的 \(\alpha,t\)，用 Python 有理数重复核查凸性 1,000 次，共约 0.028 秒。九个热矩与开放路径两份双通道压缩证书各为 190,729 与 35,283 字节。以上是本机此次回读时间及实际文件大小。原环生成、最优化、候选 \(\alpha,t\) 搜索与共享的 Wilson 幅度证书不计入这些时间。[有理回读程序](verify_overlap_return.py)

## 两篇方法原文如何用于这次比较

Ying Xie 的 v1 将 OpenAI 2026-10-06 首发中的 38 个家族分作 17、21 两组，按具体引理、已有工具、依赖与疑点记录。作者说明其调查未编译 Lean，原创性判定受所查文献范围限制。这里采用可复用的单项为“两弧对称化后，将比值上界改写成正半轴上一元多项式的非负性”。其 Wilson 系数、反例和全域证明来自上面的原项目计算。[Xie，第 3–4、11 节](https://arxiv.org/html/2610.17090v1#S4)

AlphaProof Nexus 的 v1 在 353 个已形式化的 Erdős 目标上运行完整代理，报告 9 个成功。基础代理以 Lean 错误反馈迭代，事后在这批成功目标上也找到证明，最难实例的成本可更高。原始问题 #125、#741(i) 的“密度”曾被形式化为自然密度，核对数学命题后分别修订为下密度、上密度。本次检验也冻结 \(L,K,z\)、周期热圆的两条弧及其归一，并让 \(x=23/32\) 精确击穿过强的候选。局部成本比较没有测量代理的能力或美元成本。真实 Wilson 行仍待证明 \(L\le0\)，向指定纯相转移还依赖同源匹配和无界尺度估计。[Nexus v1，第 3 节的形式化更正](https://arxiv.org/html/2605.22763v1#S3) · [第 5 节的事后比较与成本口径](https://arxiv.org/html/2605.22763v1#S5) · [指定相的重叠判据](ward_overlap_tail.md)

## 复算

在项目根将以下代码交给 Python 3，只读原始有理幅度及两份路径相关证书，使用标准库。原环字典的独立重验入口是 `python3 -B -m scalar.verify_overlap_return`。

```python
from fractions import Fraction as F
from math import ceil
from pathlib import Path
import gzip
import json

base = Path("scalar/ward_overlap_attack")
c = [F(i, 12) for i in (3, -30, 83, -88, 32)]
n = (0, F(11, 6), F(-37, 12), F(-1, 2), F(1, 4), 0)
d = (2, 25, 50, 35, 10, 1)

def value(coefficients, x):
    return sum(a*x**i for i, a in enumerate(coefficients))

def pair_ratio(x):
    return x*sum(a*(x**i + x**(8-i)) for i, a in enumerate(c)) / (1+x**10)

# Clearing x^5 gives degree <= 10, so eleven rational points check both identities.
for i in range(1, 12):
    x = F(i, 12)
    v = (1-x)**2/x
    assert x**5*value(d, v) == 1+x**10
    assert x**5*value(n, v) == pair_ratio(x)*(1+x**10)
assert pair_ratio(F(23, 32))-F(1, 33) == F(3990550375, 38521771795857009)

alpha, t = F(1, 33)+F(1, 2000000), F(31, 280)
q = [alpha*b-a for a, b in zip(n, d)]
slope = sum(i*a*t**(i-1) for i, a in enumerate(q) if i)
margin = 4*q[2]*value(q, t)-slope**2
assert min(q[2:]) > 0
assert margin == F(98466188237131423655604719, 134343306510336000000000000000000)
rows = json.loads((base/"adjacent.json").read_text())
limits = {}
for row in rows:
    if row["native_periods"] == [4, 4, 4, 12]:
        bound = alpha*F(row["W1_upper_exact"])
        limits[row["channel"]] = ceil(bound*10**9)
assert limits == {"mixed": 24770443330, "shear": 8256814444}

with gzip.open(base/"path_gram_certificate.json.gz", "rt") as stream:
    gram = next(row for row in json.load(stream) if row["channel"] == "mixed")
with gzip.open(base/"indirect_thermal_certificate.json.gz", "rt") as stream:
    thermal = next(row for row in json.load(stream) if row["channel"] == "mixed")
assert F(gram["dual"]["upper_exact"]) == F(thermal["with_W2_heat_and_paired_transfer_barrier"]["upper_exact"])
assert len(gram["cuts_after_original_18"]) == 296 and len(gram["failing_paths"]) == 42
w = next(w for w in gram["failing_paths"] if w["off_diagonal_word_id"] == 275120)
assert F(w["off_diagonal_value"]) != 0 and w["right_diagonal_id"] == 269000 and F(w["right_value"]) == 0
print(limits, "in billionths")
```
