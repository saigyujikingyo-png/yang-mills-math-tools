# 共享双方格：完整磁谱、精确全源证书与下一处边界缺口

2026-12-06。独立构造起点为 `a50bf5fb4fc5092e1db46f5b4a0db68f5d34d63e`；
提交前合入并行进展 `f4574d4ff197a237cf419e829a4b35969ed0edb8`，保留两条证明路线。
本轮把上一轮的共享通道恒等式推进为真正覆盖无限自旋空间的有限图谱证书。
图为两个共享一条边的空间方格，共七条边、六个顶点；没有把它替换为两个独立方格。
两条路线汇合并独立重放后，联合严格覆盖六个耦合点，见第6节。
四维质量间隙、外边界一致性与连续极限仍开放。

## 1. 已经通过的严格结果

电、磁耦合取普通各向同性有限图参数 beta=lambda。令 rho=ell_1/ell_0 为实际磁转移的
Perron 归一化谱比。下表接受门槛全部由 Python 标准库的精确有理数算术判断。

| beta=lambda | rho 的严格上界（向上舍入） | 精确验收门槛 | 每侧充分缓冲 | COL97 源类的窗口 TV |
|---:|---:|---:|---:|---:|
| 1 | 0.006099246816837 | <1/16 | 1 步 | <9/128<1/8 |
| 2 | 0.051218702161551 | <1/16 | 1 步 | <9/128<1/8 |
| 4 | 0.141072315435813 | <1/4 | 2 步 | <9/128<1/8 |
| 8 | 0.177381088261543 | <1/4 | 2 步 | <9/128<1/8 |
| 16 | 0.194763361244028 | <1/4 | 2 步 | <9/128<1/8 |

“全源”指孤立七边图完整规范不变 Hilbert 空间，经实际 Perron 变换后的全部中心化 L2 源；
窗口结论保留既有端点归一与 c>=1/2 条件。它包括相对 holonomy、高自旋及稀有事件源，
不局限于用于证明最大本征值下界的试函数。

完整证明：[PROOF.md](PROOF.md)。机器可读证书：[CERTIFICATES.json](CERTIFICATES.json)。

## 2. 这次实际使用的证明方法

记 Mbar=exp[lambda(h1+h2-2)/2]，Tbar=Mbar K Mbar，mu=integral Mbar²。
对完整 theta 基 (n,m,q)，电谱是

    kappa_nmq=r_n(beta)^3 r_m(beta)^3 r_q(beta),
    q=|n-m|,|n-m|+2,...,n+m.

换到归一 Gegenbauer–Legendre 角基后，磁乘法保持角指标 l，电转移保持 (n,m)。
因此完整磁加权迹能写成只含平方 recoupling 系数与一维磁矩的正项和。
试函数 Mbar 的 Rayleigh 商也有正项字符展开。最终只需严格比较

    rho <= S_upper / D_mix_lower - 1,
    S_upper >= Tr(Tbar)/mu,
    mu D_mix_lower <= ell_0(Tbar).

有限和保留 n,m<=N 的全部共享通道 q<=n+m<=2N。遗漏电迹尾显式支付为

    S_tail <= 2 A_N A_tail + A_tail²,
    A_N=sum_(n<=N)(n+1)² r_n³,

其中 A_tail 由 Bessel 正级数的阶乘几何尾包络。
磁矩使用精确 Catalan/Haar 矩和64项正 cosh 级数，剩余项也有上界。
这些上界不依赖浮点本征值、数值求积或有限矩阵本身的正性。

beta=16 的归一化电迹尾约为1.68918e-5，已计入证书。
所有保留 recoupling 系数都另用 DLMF 的阶乘 Racah 公式精确核对，合计27,600项。

## 3. 完整磁矩阵也已构造，作为独立诊断

矩阵自由实现保留完整相对轴变量。N=20 时维数为3311，磁块是两个一维 Gegenbauer
矩阵的 Kronecker 积，共享 Casimir 是每个 (n,m) 内的小三对角矩阵。

| beta=lambda | 浮点主谱比（诊断，不作接受依据） |
|---:|---:|
| 1 | 0.002966576176190714 |
| 2 | 0.02314278535440752 |
| 4 | 0.04589670730758004 |
| 8 | 0.04391387883474826 |
| 16 | 0.04360424204294155 |

它们比精确证书上界更小，属于正常的保守包络。代码使用一般初向量覆盖交换反对称扇区。
实际 Perron 近似由 q_N=K_N^(1/2)phi_N 重构为 F_N=Mbar² q_N/sqrt(ell_0^N)，
并未替换为裸磁因子；程序不会把可能的负截断值裁掉来伪造点态正性。

[完整基与数值说明](BASIS-AND-NUMERICS.md) · [根审阅复跑数据](SPECTRUM-NUMERICS.json)。

## 4. SciSpace 找到的直接适配结构

Jarvis–Rudolph 的准特征标构造提供完整 L2(SU(2)^2)^Ad 基。在这个特定的无重数双环
投影基中，乘法系数由9j符号的平方给出，可以选择为非负。
它帮助我们保留全部共享通道，同时得到可认证的正迹展开。
原文第四节切换了正规化和表示标号，本轮已核对这些转换。

非负结构常数不意味着基函数逐点非负，也不意味着三环、更高重数或有外表示腿的
边界矩阵自动保留同样的平方结构。[主来源与独立公式审查](LITERATURE.md)。

并行 [THETA T4](../THETA-CERTIFICATE.md) 已给出适合两端配对的多路径推广：
用交织子系数矩阵的正半定锥，磁乘法写为 `C'_b=sum_a V_ba C_a V_ba*`。
本轮独立审查确认这个完全正结构与维数正规化；重耦合矩阵出现负坐标并不破坏它。
当前待解决的是它与一般块外条件、实际全局 Perron 源权及统一 Schur 余量的连接。

## 5. 下一处真实缺口

当前孤立图的全源谱门槛已经通过。下一步优先检查**外边界表示通道和实际全局源权**，
而不是继续把已通过的双环真空块当成开放问题。

全局规范不变状态可以让表示电荷穿过局部块边界，并由外部抵消；这不等于孤立图的
六个顶点各自无外表示腿。外部 plaquette 还会改变磁因子和全局 Perron 权重。
因此，这组五点证书不能直接拼接成大格点或固定物理缓冲结论。

协作入口：[CORE-GAP-HANDOFF.md](CORE-GAP-HANDOFF.md)。其中明确给出跨边界 Wilson 环、
最小 fundamental 外腿重数例子、Schur 目标，以及不随体积失控的验收要求。

## 6. 与并行 THETA 证书汇合后的结论

上游 `f4574d4` 的另一条路线用正概率融合步、整数向外舍入的 Poisson 展开，
再以 `Tr(B_N²)` 和有理试向量约束激发谱。较大的磁路径区域保留出域再返回的路径，
剩余 Poisson 尾和三角耦合的无限电尾另行支付。
本轮经过解析审阅，并由协作者和根审阅者分别完整复跑四个点。

| beta=lambda | 已严格接受的 rho 门槛 | 每侧充分缓冲 | 合格窗口 TV | 依据 |
|---:|---:|---:|---:|---|
| 1 | <1/16 | 1步 | <9/128 | 本包 trace/Rayleigh |
| 2 | <1/16 | 1步 | <9/128 | 本包 trace/Rayleigh |
| 2.299188 | <1/10 | 1步 | <3/25<1/8 | 并行 Poisson/trace²，已独立复跑 |
| 4 | <1/10 | 1步 | <3/25<1/8 | 并行 Poisson/trace²，已独立复跑 |
| 8 | <1/10 | 1步 | <3/25<1/8 | 并行 Poisson/trace²，已独立复跑 |
| 16 | <1/4 | 2步 | <9/128 | 本包 trace/Rayleigh |

上表列共同可用的明确有理门槛，不宣称每个数字都是最优上界。
第1节保留本包五点 trace 证书自身的上界，便于独立核对两种方法。

新增独立重放器保存完整有理数 Rayleigh 下界、trace²上界、电尾、正 margin 和验收 slack；
显式拒绝关闭原脚本断言的优化运行，并检查整数乘法及累加不会溢出。
[根审阅复跑记录](UPSTREAM-POISSON-REPLAY.json) ·
[谱证书独立审阅](UPSTREAM-SPECTRAL-REVIEW.md) ·
[矩阵 CP 独立审阅](UPSTREAM-CP-REVIEW.md)。

融合矩阵还通过1,436项精确独立比较。上游浮点脚本的磁截断和对称初向量问题，
与其严格 Poisson 证书分开记录在 [AUDIT.md](AUDIT.md)；本轮没有观察到它报告的
主谱比出错，也没有把浮点结果提升为证明。

## 7. 从仓库根目录复算

```sh
python -I -B scalar/two_plaquette_certificate.py
python -I -B scalar/two_plaquette_strong_coupling_certificate.py
python -I -B scalar/two_plaquette_basis_checks.py
python -I -B scalar/two_plaquette_spectrum.py
python -I -B scalar/airy_theta_independent_replay.py
```

前两项只需标准库。后三项按各自功能使用 NumPy、SciPy、SymPy，
精确算术与浮点谱分别标注。额外独立检查为
`scalar/two_plaquette_multiplication_checks.py` 和 `scalar/two_plaquette_fusion_checks.py`。
证明范围、实际执行、反向对照及来源哈希见 [AUDIT.md](AUDIT.md)。
本轮没有外部消息派送、Fable 新会话、Lean 核验或四维生产链。
