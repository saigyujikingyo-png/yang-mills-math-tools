# 当前缺口集中进攻：完整时钟、磁作用与全源边界稳定性

2026-12-06。本包首批提交 `3805e0ebd74d4671b34e7d04f3fa1b27e135b661`；
随后汇合上游 E3/E4 提交 `1c30b19f3ad780dea0f8858028061ccce63177d8` 与检查脚本
`591c53139993b0832a4325d3f6b356c181bc1e96`，完成独立解析审查并继续推进到共享双方格。
四维普通各向同性 Wilson 族的统一质量间隙仍未证明。

后续状态：完整共享双方格谱门槛现已通过，见
[五点精确全源证书与边界协作报告](../two-plaquette-spectrum-20261206/README.md)及
[并行 THETA/Poisson 构造](../THETA-CERTIFICATE.md)。以下保留本包早期推导，
其中“本轮”指首批攻击更新；当前未闭合的是带外表示腿的实际块边界与物理尺度一致性。

## 1. 当前证明状态

| 对象 | 已得到的结果 | 范围与证据 |
|---|---|---|
| 无磁单链接完整时钟 E3 | 所有 beta>0、0<t<=beta，严格证明 `t E tr(C²)<E tr C` | 径向负实根流与正缺陷公式；经过两个独立数学审阅及根审阅，无数值前提 |
| 较强的点态协方差界 | beta<=2 时 `C_t(z)<=I/(2-beta+t)` | 独立简短证明仍有效；beta>2 的对应点态目标确实失败，与平均定理相容 |
| 旧 FC 拆分与 DIL/INT | FC 恒等式保持成立；两个静态符号猜想仍未证明 | 已退出完整无磁时钟的必需证明链，可保留为额外结构猜想 |
| 无磁 Wilson 圆周 J4 | 基本迹 holonomy、同步时钟、奇数时距的 `tG<1` | E3 关闭既有乘积约化的缺失输入；不是任意字符或任意源结论 |
| 真实磁作用单方格 E4 | 全时钟字符通道约化，保留 `F=M psi_0` | 解析公式已独立复核；上游五维数值表未经本包独立重算，也不是区间证书 |
| 单方格无限字符谱 | beta=lambda=1,2,4,8,16 的 `ell_1/ell_0<1/16` | 精确有理数证书包含无限尾，不依赖浮点本征值 |
| 单方格全源窗口律 | 合格非负归一源、c>=1/2、一步双侧缓冲给 `TV<9/128<1/8` | 覆盖整个 class-function Hilbert 空间；不是固定物理尺度的四维扩盒界 |
| 相邻双方格 | 外圈 holonomy 与共享边 spin 0/1 正磁混合；后续已覆盖全部共享表示 | 原恒等式保留；全源无限自旋谱证书见后续包 |
| 双方格的完整谱认证 | beta=lambda=1,2,4,8,16 的精确 trace/Rayleigh 证书 | 后续包支付全部电尾、磁级数尾与27,600项精确 Racah 核对；另保留并行 THETA/Poisson 证书 |
| 任意 F 的统一时钟上限 | SU(2) 双 cap 反例在 beta=4 给 `beta G(beta)>2` | F 中心偶、源中心奇；排除群紧致性与一般 Perron 一致性足够的说法，不反驳普通 Wilson 目标 |

入口：[E3 原证明](../FULL-CLOCK-MAGNETIC.md) · [完整独立审查](FULL-CLOCK-INDEPENDENT-REVIEW.md) ·
[精确谱与边界证书](PLAQUETTE-CERTIFICATE.md) · [共享双方格](TWO-PLAQUETTE-CHANNELS.md) ·
[磁模型与反例](MAGNETIC-TRANSFER-AND-CLOCK.md)。

## 2. 已关闭的无磁缺口：新的正缺陷公式

令 b=beta-t、s=|z|²，`f_b(s)=E_0 exp(b|X+Y|²/2+sqrt(s)(X+Y)_1)`。
起点的 Bessel 乘积只有负实零点；径向热算子 `L=2s D²+4D` 保持这一性质。
局部一致极限、Hurwitz 与阶至多 1/2 的 Hadamard 分解给

    f_b(s)=f_b(0) product_j(1+s/lambda_j),  lambda_j>0.

记 h=tr C，c_parallel/c_perp 为径向/横向特征值。真实 mark 律的径向分部积分给

    E tr C-t E tr(C²)
      =t E[(2h+r h')/r²+c_parallel(c_perp-c_parallel)] > 0,

因为

    2h+r h'=16 sum_j lambda_j²/(r²+lambda_j)³ > 0,
    0<=c_parallel<=c_perp.

原点可积性、无穷边界项和多重零点已逐一核对。SciSpace 找到的
Kozitsky–Wolowski 半群定理提供直接可用的另一条保根依据，参数对应见审查记录。

此证明还适用于所有整数 d>=4 的 S^(d-1) 旋转对称紧自旋双点模型；因此它是可靠校准，
其机制本身不能替代非阿贝尔多方格分析。d=2,3 不受这个证明覆盖，未据此断言其失败。

原来的 FC 恒等式

    E tr C-t E tr(C²)=E[R+rR'-t Delta J],
    J=R+|grad log H|²/2=2+2 tr Cov(X,Y|z)

仍正确；`R+rR'>=0` 与 `Delta J<=0` 仍是未证的充分猜想，但 E3 已绕过它们。
详见保留的 [早期点态证明与 FC 拆分](CLOCK-PROOF.md)。

## 3. 磁模型：从全源单方格证书走向共享通道

### 3.1 单方格：真实权重与全 Hilbert 空间

单空间方格的电转移在字符基上为 `K_nn=r_n(beta)^4`，实际转移为 `T=M K M`。
实际平稳配对的半空间因子是 `F=M psi_0`，不能只取裸磁因子。
正项 Bessel 级数给磁矩阵、无限字符尾和 Rayleigh 商的精确有理数包络。

本包证书用 `rho<=(S-L)/L`：S 是无限算子的总迹上界，L 是最大本征值的 Rayleigh 下界。
五个耦合点均严格小于 1/16。Perron 归一化因此控制整个中心化 class-function 空间。
对实际窗口密度 `(P^bL f)(X_t1)(P^bR f)(X_t2)/c`，得到

    TV<=rho^b+2rho^(2b)<9/128<1/8,  b>=1, c>=1/2.

E4 另外将单方格全时钟约化到四个径向变量、一个 holonomy 角及一维隐藏径向系数。
已核对 Clebsch–Gordan 通道、端点、源方差和实际 Perron 因子。
正的单链接表示通道并不意味着全部字符和所有相互作用收缩项非负。

单方格全局 trace-minus-vacuum 证书不能直接扩盒：即使独立的有隙单元也会累积激发态总迹。
因此继续工作必须支付保留空间与遗漏空间的耦合，并保留块外源权。

### 3.2 两个共享边的方格：已定位最小遗漏量

把各自外侧三个链接的乘积记为 A、B，共享链接为 C，定义

    H1=A C^-1,  H2=C B^-1,  Hout=A B^-1=H1 H2,
    h_i=ReTr(H_i)/2,
    p=I2(beta)/I1(beta),  q=I3(beta)/I1(beta).

精确电转移满足

    K(h1 h2)=p^6[q h1 h2+(1-q)h_out/4].

所以只保留 h1、h2 的任意函数而丢弃相对 holonomy 并不闭合。最低共享通道可取

    e0=2h_out,
    e1=(8/sqrt(3))(h1 h2-h_out/4),
    K e0=p^6 e0,  K e1=p^6 q e1.

它们 Haar 正交归一。对普通双方格磁乘子 `M=exp(lambda(h1+h2)/2)`，令
`Z=Z4(lambda), m=Z''/Z`，严格有

    <e0,M² e1> = [4/(3sqrt(3))] Z² (4m-1)(2m+1)
               =lambda²/(4sqrt(3))+O(lambda^4)>0  (lambda>0).

这已经给出首个具体的磁混合项。二维子空间只在电转移下闭合，磁乘法会连到真空与更高自旋。
其正的 2x2 Gram 块不能当成全源谱间隙。本轮还给出完整自旋截断的算子尾界：
若所有保留标签 2j<=N 且 beta/[2(N+3)]<1，则

    ||Tbar-T_N||<=tau_N=min(1,(beta/2)^(N+1)/(N+2)!),
    rho<=min(1,(U1+tau_N)/L0).

这里 L0、U1 必须分别是真实有限磁矩阵首、次特征值的严谨包络。
此处原先提出的门槛为 `L0>U1+tau_N`；后续完整谱证书现已关闭指定耦合点的孤立双方格问题。
详细推导、可执行检查及接下来的 Schur 目标见
[共享双方格记录](TWO-PLAQUETTE-CHANNELS.md)。

## 4. 现在真正需要进攻的接口

1. **共享与外部边界。** 在实际 `F=M psi_0` 下，保留 outer holonomy、交织子和必要高自旋通道；
   给遗漏空间的可认证余项，而不是把单方格正通道逐个相乘。
2. **同一物理源的完整损失。** 源方差用独立源参数，固定实际 Perron 权重；全时钟积分必须
   保留该源的权重，不能用终点斜率或少数迹探针替代。
3. **固定正物理缓冲。** 对原始各向同性 Wilson 律证明 COL97 共同好区域的密度比较，
   同时支付普通律和双端倾斜律下的异常概率；或给等价的源相对保留 Schur 正余量。
4. **连续极限和扩盒。** 处理稀有源、中心扇区、指定真空与稠密物理源，以及 a->0 后的体积极限。

对中心化单位真低模 `Pw=(1-d)w`，精确端点关系是

    V(0)=(2-d)/2,  V(beta)=d/2,
    J=log[V(0)/V(beta)]=log[(2-d)/d].

若固定物理能量使 d~a，则 J~log(1/a)。因此“所有源的有界早期成本 + 全程 tG 常数上界”
给出的 O(log beta) 预算，沿 beta~log(1/a) 的弱耦合轨道会过强。
下一步应在固定物理粗时距比较源损失，而不是无条件推广无磁一链接的 tG<1。
这是尺度一致性检查，不是对实际 Wilson 谱的存在性证明。

## 5. 复算与审查记录

从仓库根目录运行：

```sh
python -I -B scalar/one_plaquette_certificate.py
python -I -B scalar/one_plaquette_spectrum.py
python -I -B scalar/clock_proof_checks.py
python -I -B research/convergence-airy-gccr-20261206/attack-update-20261206/check_clock_reduction.py
python -I -B research/convergence-airy-gccr-20261206/attack-update-20261206/check_magnetic.py
python -I -B scalar/two_plaquette_channels.py
```

第一项仅需 Python 标准库，谱接受门槛全部为精确有理数比较。其他脚本的符号或代数检查与
浮点诊断分别注明；459 个无磁径向积分点不能替代 E3 的全域解析证明。
`explore_clock_signs.py` 是可选猜想扫描，已不在必要验证链上。

本轮读了仓库既有 Fable 回件，没有新启动 Fable 会话，没有 Lean 核验或四维生产链。
固定来源、并发提交整合与实际执行范围见 [AUDIT.md](AUDIT.md)，原始文献见 [LITERATURE.md](LITERATURE.md)。
