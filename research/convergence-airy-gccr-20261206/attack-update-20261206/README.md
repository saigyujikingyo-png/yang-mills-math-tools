# 当前缺口集中进攻：完整时钟、磁作用与全源边界稳定性

2026-12-06。接续固定输入 `4b24ff1b1b0a60cd77f7351bb813c4e09370d898`。
这是增量研究包：包含解析证明、精确有理数有限模型证书、反例和明确标出的未证命题。
四维普通各向同性 Wilson 族的统一质量间隙仍未证明。

## 1. 本轮具体推进了什么

| 对象 | 本轮结果 | 状态与边界 |
|---|---|---|
| 无磁单链接完整时钟 | 对所有 `0<beta<=2`、`0<t<=beta`，证明 `Cov(S|z)<=I/(2-beta+t)`，从而完整平均时钟成立 | 解析证明，经独立二读；不覆盖 beta>2 的中间时钟 |
| 弱耦合中间时钟 | 精确拆分缺陷为 `E[R+rR'-t Delta J]`；终点独立性以 `J_0=2` 进入 | 恒等式已推导；DIL/INT 两个静态符号条件仍开放 |
| 最小真实磁相互作用 | 单空间方格的规范不变转移严格约化为 `T=M diag(r_n^4) M`，保留实际 Perron 权重 | 有限空间图的精确约化；不是四维块的自动替代 |
| 无限字符尾与全源谱 | 在 beta=lambda=1,2,4,8,16，精确有理数证书给 `ell_1/ell_0<1/16` | 包含无限秩尾；不依赖浮点本征值的正确性 |
| 该有限磁模型的边界律 | 对满足 c>=1/2 的全部非负归一源，一步双侧缓冲给 `TV<9/128<1/8` | 全 class-function Hilbert 空间，非有限探针采样；固定物理缓冲与扩盒尚未支付 |
| 任意 F 的普适时钟上限 | 构造真正 SU(2) Haar 密度、中心对称的双 cap 反例，beta=4 时 `beta G(beta)>2` | 排除只靠群紧致性、中心对称、终端独立性或一般 Perron 一致性的证明；源为中心奇，F 不是 Wilson 势 |

主要推导：[完整时钟](CLOCK-PROOF.md) · [磁模型与反例](MAGNETIC-TRANSFER-AND-CLOCK.md) · [精确谱与边界证书](PLAQUETTE-CERTIFICATE.md)。

## 2. 主攻方向为何收窄到这里

父提交已给单链接终点证明 E1、实际同半空间权重的伸缩恒等式 E2。
PR #1 已给坏几何事件在普通律与双端源倾斜律下的部分概率预算；共同好区域内的密度比较仍未闭合。
Fable 的 COL87–98 审阅将 COL97 的标签判据还原成真实窗口边界记忆，并强调源权和缓冲的量词。

因此本轮选择两条可相互检查的主线：先把单链接的中间时钟写成可直接攻击的静态不等式；再加入最小真实磁项，建立能覆盖全部物理源的有限模型阳性对照。局部非退化、辅助采样收敛和实际欧氏时间谱分别保留原有含义。

### 2.1 无磁时钟：一个完整区间，两个剩余静态命题

令 `alpha=beta-t`，`H_alpha(z)=integral exp(z.(x+y)+alpha x.y) dxdy`，
`L_alpha=log H_alpha`，`C=Hess L_alpha`，`R=tr C`，`J=R+|grad L_alpha|^2/2`。
用真实 mark 律 `p_t(z) proportional to exp(-|z|^2/(2t)) H_alpha(z)`，严格有

    E tr C - t E tr C^2 = E[R(r)+r R'(r)-t Delta J(r)].

其中 `J=2+2 tr Cov(X,Y|z)`。终点 alpha=0 时 J 为常数，因而不会出现额外项；中间时钟必须支付 `Delta J`。

当前最具体的两个充分命题为

    DIL: R_alpha(r)+r R_alpha'(r)>=0,
    INT: Delta J_alpha(r)<=0,

要求所有 alpha,r>=0。两者目前仍未证明。有限扫描没有反例，但不能替代全域符号控制。
已证明的 beta<=2 区间使用精确 Hubbard–Stratonovich 表示与 Brascamp–Lieb 方差界。
beta>2 时，终点 z=0 已直接否定 `beta C(z)<=I`；下一轮必须利用真实平均或上述分部积分后的结构。

### 2.2 磁模型：覆盖全部源，而不是只拟合一个衰减率

在单空间方格上，完整物理 Hilbert 空间由 SU(2) 字符构成。电作用对角、磁作用非对角；用正项 Bessel 级数可以对磁矩阵、无限字符尾和 Rayleigh 商作精确有理数包络。

认证使用 `rho<=(S-L)/L`：S 是无限算子的总迹上界，L 是真空最大本征值的 Rayleigh 下界。
五个耦合点均严格小于 1/16。真空 Perron 归一化随后给物理 P 在整个中心化 class-function 空间上的收缩。

双端倾斜律的真窗口密度为 `(P^bL f)(X_t1)(P^bR f)(X_t2)/c`，故对所有合格源

    TV <= rho^b + 2rho^(2b).

这直接把磁模型证书接到了现有 COL97 窗口接口。它不是用一次热浴刷新替代欧氏时间，也没有把磁因子 M 当成实际半空间权重；实际权重是 `F=M psi_0`。

下一步需要面对共享 plaquette、真实外部边界与随空间体积增长的保留变量。
单方格的全局 trace-minus-vacuum 证书不会自动扩盒：独立的许多有隙单元也会积累激发态总迹。
应保持块外源权，控制保留空间与遗漏空间的耦合或实际边界影响，而不是直接要求全盒热迹接近秩一。

## 3. 已经排除的错误简化

1. **从 beta>2 的逐 mark 上界入手。** 在 t=beta,z=0，`C=I/2`，点态目标的缺陷是 `2-beta<0`；平均终点仍可成立。
2. **只使用 SU(2) 紧致性、中心对称和终端条件独立。** 显式 cap 模型给 `beta G>2`；普通 Wilson 磁作用的特殊结构必须进入。
3. **把求解实际 Perron 函数前的裸磁权重当成平稳权重。** F 必须含 psi_0；计算源方差时用独立源倾斜参数 xi，固定物理 F，不对随 lambda 变化的 psi_0 求导冒充源方差。
4. **从有限字符截断的浮点特征值推出全空间结论。** 本轮证书显式支付无限尾，浮点表另列为诊断。

## 4. 尚未闭合的四维缺口

- beta>2 的无磁单链接全区间平均时钟，尤其 DIL/INT 的解析符号控制。
- 实际多 plaquette 的磁/Perron 半空间权重下，同一源的完整时钟累计损失；不能只看终点或半程。
- 真实普通 Wilson 窗口内，固定正物理缓冲下的共同好区域密度比较或等价的保留 Schur 正余量。
- 稀有源、中心扇区、连续极限、扩盒，以及指定真空/稠密物理源的匹配。

本轮没有给上述四维缺口重新命名后当作已解，也没有将单方格有限能隙用于外推四维质量数值。

## 5. 复算入口与状态

从仓库根目录运行：

```sh
python -I -B scalar/one_plaquette_certificate.py
python -I -B scalar/one_plaquette_spectrum.py
python -I -B research/convergence-airy-gccr-20261206/attack-update-20261206/check_clock_reduction.py
python -I -B research/convergence-airy-gccr-20261206/attack-update-20261206/check_magnetic.py
```

第一项仅需 Python 标准库，接受门槛全部为精确有理数比较。其他项使用 NumPy/SciPy，并明确属于非区间数值诊断。
`explore_clock_signs.py` 是可选候选符号扫描，不是定理检查器。

本轮三个并行数学工作单元和根审阅进行了推导与交叉核对；读取了仓库既有 Fable 回件，本轮没有新启动 Fable 会话。没有运行 Lean 或四维 Wilson 生产链。
固定来源、实际验证与保留边界见 [AUDIT.md](AUDIT.md)，针对性文献核对见 [LITERATURE.md](LITERATURE.md)。
