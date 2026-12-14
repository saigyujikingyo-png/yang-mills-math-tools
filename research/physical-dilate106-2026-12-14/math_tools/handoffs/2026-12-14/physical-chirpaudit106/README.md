# 第 106 轮　斜切选点、频带保号与一组同时消极点的热谱

独立核对 [WINDOW](../physical-dilate106/WINDOW.md)、[CHOICE](../physical-dilate106/CHOICE.md)、
[SIGN](../physical-dilate106/SIGN.md)、[TRANSFER](../physical-dilate106/TRANSFER.md)。
以下以[第 88 轮 PACKET](../../2026-12-13/physical-angle88/PACKET.md) 的相容极限表为前提。
复算没有发现影响主稿 (9)–(11) 的定量错误。第 2 节另给一个充分条件，
第 3 节的反向对照严格限于逐分母的局部估计。

## 1　幂次、误差和可供选取的分母

写 \(T_0=px/Q,\ \tau=Q/q,\ T=\tau T_0,\ U=x/q,\ V=2px\)，令
\[
 H=1+T_0E+Q^3(1+\log Q)^A,\quad R=\sqrt H+H/Q,\quad d=\tau D_0 R.
\]
斜坐标 \((t+X,X-t)\) 没有除以 \(\sqrt 2\)。
在 \(t=T(1+w),\ h=-Tw\) 上，两条周期取系数行
\((a,b),(-q,p)\)，其中 \(ap+bq=1\)。
所得 \(U,V(1+w)\) 满足 \(UV(1+w)/2=tx\)，斜角为
\(1/[2pq(1+w)]-a/q\)。因此主稿的符号、\(2p^2m\) 和斜热时长均与 PACKET (5) 相同。
所有分母在实极限表形成后选择。

**标量窗的限制。** 对 WINDOW §1 的条带半宽 \(H_0\)，取
\(\rho=|\tanh(\pi L/(4H_0))|\)。圆盘上的正调和函数在半径 \(r>\rho\)
的 Poisson 下界为 \((r-\rho)/(r+\rho)\) 倍中心值。
令 \(r\uparrow1\) 恰得 \(e^{-\pi |L|/(2H_0)}\)，与 WINDOW (2) 同阶的
\(\operatorname{sech}(\pi L/(2H_0))\) 也有正确的系数。
这里要求整个条带逐点非负，不能将它代入仅对离散谱总和保号的 SIGN。

**可以选到正比例的好分母。** 用
\[
 B_i=T_0 E_i,\quad h_i=\operatorname{sech}\frac{2\pi p(m_i-m)}{QD_0R},\quad
 F(t)=\log\sum_i h_i e^{-tB_i}.
\]
在 \([1/4,3/2]\) 有 \(-2H\le F\le CH\)。下界只用一根，上界用普通短时迹。
对 \(\mu=F''\mathbf 1_{[3/8,5/4]}\,dt\)，割线给 \(\mu(\mathbb R)\le CH\)。
限定 \(q\equiv1\pmod p\)，中心 \(\tau\in[2/3,3/4]\) 数量为 \(N\asymp_p Q\)，
间距至少 \(1/(4Q)\)。若某中心存在 \(a\ge1/Q\) 使
\(\mu[\tau-a,\tau+a]>KHa\)，为它选一个这样的区间。
从大到小贪心保留不交区间，其三倍覆盖全部坏中心。每个三倍区间
至多含 \(1+24Qa\le25Qa\) 个中心，故坏中心数至多 \(25Q\mu(\mathbb R)/(KH)\)。
预定任意 \(0<\alpha<1\)，取 \(K=K(p,\alpha)\) 大即可保留至少 \((1-\alpha)N\) 个。
每个好中心对所有 \(|v|\le1/16\) 都有
\[
 0\le F(\tau+v)-F(\tau)-vF'(\tau)
 \le |v| KH\max(|v|,Q^{-1}).
\]
这也给出不经连续点再取整的核验。中心化矩母函数要代入 **\(-\tau v\)**，
因为 \(z_i=\tau(B_i+F'(\tau))\)。取 \(v_0=1/R\) 得
\(H v_0^2\le1,\ (H/Q)v_0\le1,\ d v_0\ge D_0/2\)。

**保号与移线。** 用 \(W=(d/2)\operatorname{sech}(\pi dw/2)e^{-K_0Hw^2}\)。
中心项 \(|z|\le d/4\) 的整线 Fourier 实部，在卷积前为
\(\cosh(x)\cos(y)/(\sinh^2(x)+\cos^2(y))\)，其中 \(y=z/d\)。
它至少为 \(\cos(1/4)\operatorname{sech}(x)\)。卷积的频移
\(G\sim N(0,2K_0H)\) 只使下界乘上
\(\mathbb E e^{-|G|/d}\ge1-2\sqrt{K_0H/\pi}/d\)。
远项沿频差指向移至 \(\pm2i/d\)，穿过一个极点，模系数为
\(2e^{K_0H/d^2-|\omega|/d}\)。水平边模多出
\(e^{4K_0H/d^2-2|\omega|/d}\)，两者均能以同一 \(h_i\) 求和。
由上式的矩母函数，带权尾部在 \(0\le u\le r<1/64\) 满足
\[
 \mathbb E_*[\mathbf1_{|z|>d/4}e^{u|z|}]
 \le 2\exp[-D_0/8+3K+2KH u^2+K(H/Q)u].
\]
先令 \(K_0>2K\) 且 \(K_0r^2\) 支付两端普通热迹，再增大 \(D_0\)，使
\(K(H/Q)\le(\pi/2-1)d\)。水平边余下的 \(d e^{-d|u|}\) 积分有界。
竖边频率因子至多一，只用 \(e^{C H-K_0Hr^2}\)。实轴延长也只在中心项使用。
这就复核了 SIGN (6) 的总和保号。

在斜侧要改移至 \(\pm i/(2d)\)，双曲正割模至多实轴值的 \(\sqrt 2\) 倍。
设 \(D=(1+u)^2+v^2\)，令 \(|D-1|\le\epsilon/4\)，并记
\(y=n/(2p^2m)\)。带外 \(|1-y|>\epsilon\) 上
\[
 \left|1-y/D\right|\ge \tfrac14\epsilon(1+|y|),
 \qquad \operatorname{sgn}(1-y/D)=\operatorname{sgn}(1-y).
\]
因此 PACKET (4) 支付的是分组后每条路径上的全部扇区。
\(qdH=D_0(H^2+QH^{3/2})\le 2D_0H^2\)，后一个不等式用 \(H\ge Q^2\)。
在 \(Q\asymp c_* E^{1/4}(1+\log(2+E))^{-A/4}\) 上，
\(H^2\asymp_{c_*} E^{3/2}(1+\log(2+E))^{A/2}\)。
PACKET (1) 的驻相增益未进入这一步，主稿保证的是 (2)–(3) 的伴随态。
若采用[第 90 轮 WEYL (N3)–(N4)](../../2026-12-13/physical-infra90/WEYL.md)
的上游输入，普通短时上界可取 \(A=0\)，再由
[SECOND (7)–(8)](../../2026-12-13/physical-shift87/SECOND.md) 传给斜迹。

实轴上先按 SECOND (9) 给 \(E^D_i(V(1+w))\ge (1-Cr)E^D_i(V)-C\)。
例如把实际半宽取成 \(r/\max(1,C)\)，则可保留主稿 (15) 的 \(1-r\)。
\(b_*r\le4C_1rTE\)，再取 \(r,\eta\) 使
\((1-r-\eta)(1+\epsilon)>1+4C_1r+\epsilon/2\)。
最后 \(Q^3(1+\log Q)^A/(TE)=O(c_*^4)\) 可压低短迹余量。
二次换轴为 \((2X,-2t)\)，空间周长除二，能量乘二。
两次相对误差可各取 \(\epsilon/3\)。频带给的是至少一根，未得到单态动量上端。

## 2　更低门槛的一个充分条件

以下是条件推论。改用 \(s=\tau w\)，令
\(M=2\pi p m/Q,\ \omega_i=2\pi p m_i/Q\)，\(B_i=T_0 E_i\)。
预定 \(d_1\ge1\)，固定充分大的 \(A_0\)，截断 \(B_i\le A_0 H\)。
对充分大的固定 \(K_1\)，置 \(L=K_1 H d_1^2\)，
\[
 a_i=\exp[-\tau B_i-(\omega_i-M)^2/(4L)],\qquad A_q=\sum a_i.
\]
假定某个候选分母和某个 \(b_0\in[0,A_0H]\) 满足
\[
       A_q^{-1}\sum a_i \exp(|B_i-b_0|/d_1)\le C_0.                 \tag{A}
\]
这里 \(C_0\) 先于 \(K_1\) 固定。则 **\(m\ge C QH d_1\)** 足以得到单次伴随态。
\(d_1=Q\) 时门槛为 \(O(EQ)\)，\(d_1=1\) 时为 \(O(E)\)。
若两次检验分别满足条件，才可作二次传递。

乘 \(\sqrt{L/\pi}\exp(-Ls^2+b_0s+iMs)\) 检验。在截断窗内补全实线，
单项实部恰为
\[
 a_i e^{z_i^2/(4L)}\cos(z_i(\omega_i-M)/(2L)),\qquad z_i=B_i-b_0 .
\]
在 \(|\omega_i-M|\le J\sqrt{LH}\) 上，损失的正部除以 \(A_q\) 至多
\[
 \frac{J}{2\sqrt{K_1}}\mathbb E_a
      [(|z_i|/d_1)e^{|z_i|/(2d_1)}]\le \frac{J C_0}{2\sqrt{K_1}},
\]
因为 \(K_1\ge A_0\)，且 \(x e^{x/2}\le e^x\)。
其余频率用 \(e^{-J^2H/4+A_0^2H/(4K_1)+CH}\)。
先定 \(J\) 大，再增大 \(K_1\)。
实区间半宽 \(r<1/16\) 固定，\(B_i>A_0H\) 时以
\(\sum e^{-B_i/8}\le e^{CH}\) 支付，误差至多
\(e^{CH-A_0 H/4+A_0^2H/(4K_1)}\)。
补长误差为 \(O(e^{CH-Lr^2/4})\)。先定 \(r\) 后取 \(A_0\) 大，
上述各误差可小于 \(o(e^{-H})\)。

斜侧按带外符号移高 \(r/(2d_1)\)，水平边至多
\(C\exp(CH+K_1Hr^2/4-c_\epsilon Mr/(2d_1))\)，
竖边至多 \(C\sqrt{K_1 H}\exp[(C+A_0r-3K_1r^2/4)H]\)。
先取 \(K_1\) 足够大，最后增大门槛常数。带内留在实轴，
高斯积分费 \(e^{A_0^2H/(4K_1)}\)，再增大 \(K_1\) 可置于 \(\epsilon TE/8\)
的指数预算内。其余热尾比较如第 1 节。

## 3　反向对照　所有候选分母都能同时消去最近极点

这组有限参数例子同时保留整数动量、整数重数、原轴实扭角正性、
无对数的短时上界、逐分母的局部斜解析上界和实支斜率界。
它没有第 88 轮的整张相容斜谱表。用途是判断第 1 节所用的局部信息能否单独给出更低幂次。

取 \(p=x=1,\ Q\ge 8\)，设
\[
 c=2\pi/Q,\quad R=Q^2\log 2,\quad u=\pi/R,\quad \beta=cu,\quad
 N=2^{Q^2},\quad N_0=2^{32Q^3},\quad B=16Q^3,
 \quad D_j=(1+u^2)R/\tau_j,\quad \tau_j=Q/j .
\]
\(j\) 遍历 \(Q,\ldots,2Q\)。除了一个真空，取任意子集 \(S\) 和整数 \(k\)，
赋予动量 \(k\)、能量 \(Q(B+\sum_{j\in S}D_j+\beta |k|)\)、重数 \(N_0 N^{|S|}\)。
对 \(z=Qt>0\) 和实弧度 \(\theta\)，有
\[
 Z(t,\theta)=1+N_0 e^{-Bz}F(z)P(z,\theta),\quad
 F(z)=\prod_j(1+Ne^{-D_j z}),\quad
 P(z,\theta)=\frac{\sinh(\beta z)}{\cosh(\beta z)-\cos\theta}>0 .
\]
由于 \(F(z)\le e^{3Q^3}\)，\(P(z,0)\le 1+C Q^2/t\)，
在 \(t\le 4/Q\) 和 \(4/Q<t\le1\) 分段即可得 \(\log Z(t,0)\le C t^{-3}\)，
常数与 \(Q\) 无关。每根都满足 \(|k|\le C E^{3/2}\)。

**选点障碍。** 任意正的频率权 \(h(k)\) 只要加权和收敛，非真空中固定
\(k\) 及 \(S\setminus\{q\}\) 后，\(q\) 的入选与否在 \(\tau_q\) 的热权比恰为
\[
 Ne^{-D_q\tau_q}=e^{-\pi^2/R}.
\]
两点间距 \(D_q\asymp Q^2\)，且两点概率都至少 \(1/3\)。
非真空中仅 \(k=0,S=\varnothing\) 的权已是对应真空权的
\(N_0e^{-B\tau_q}>e^{Q^3}\) 倍。故对任意中心 \(b_0\)，
\(\mathbb E|B_i-b_0|\gtrsim Q^2\) 在每个候选分母成立。
当 \(E\asymp Q^4\) 时这正是 \(H/Q\)。
此处先对未截断热权陈述。对 (A) 的高斯权，取 \(A_0\) 充分大，
省去的总质量不超过 \(e^{CH-A_0H/4}\)，而 \(A_q\ge e^{-H}\)。
保留与中心相距至少 \(D_q/2\) 的概率仍有固定下界。

**所有斜切的同一消极点公式。** 沿第 88 轮的实曲线令
\(z=\tau_q+s,\ \theta=-cs\)，则
\[
 P(z,-cs)=\sum_{\sigma=\pm1}
     \frac1{1-\exp[-\beta z-\sigma i c s]}-1.
\]
最近的两个极点为 \(s_\sigma=-\beta\tau_q/(\beta+\sigma i c)\)。
在两点上都精确满足
\[
 D_q(\tau_q+s_\sigma)=R+\sigma i\pi,
 \qquad 1+Ne^{-D_q(\tau_q+s_\sigma)}=0.                            \tag{B}
\]
其余极点距零至少 \(Q/2\)。于是
\(g_q(s)=e^{-Bz}F(z)P(z,-cs)\) 在 \(|s|\le1/8\) 全纯。
圆周上 \(b_\sigma=\beta\tau_q+(\beta+\sigma i c)s\) 满足
\(c/20<|b_\sigma|<1/6\)，由指数级数余项得
\(|1-e^{-b_\sigma}|\ge c/32\)。又 \(\Re z\ge3/8\)，故由最大模原理
\[
 \sup_{|s|\le1/8}|g_q(s)|\le C Q e^{-3Q^3}.
\]
在每个分母上单独用 \(d_0=1+N_0g_q(s),\ d_n=0\ (n\ne0)\)
就满足实检验恒等式及 PACKET (4) 在此邻域的上界。
实区间甚至可写成一个真空加重数 \(N_0\) 的一根
\(\Lambda_q(V')=q\log g_q(\tau_q(V'/2-1))\)，在 \(U=1/q\) 读取。
它有 \(-\Lambda_q\gtrsim qQ^3,\ |\Lambda'_q|\lesssim qQ^3\)。
后式用 \(|(\log F)'|\le\sum D_j\lesssim Q^3\) 和
\(|(\log P)'|\lesssim1+c/\beta\lesssim Q^2\)，由上式实双曲函数直接微分即得。

取 \(k=Q^6, S=\varnothing\)，能量为 \((16+2\pi^2/\log 2)Q^4\)。
给定任意充分小的固定 \(c_*\)，可以把验算能量上端取为 \(E=(Q/c_*)^4\)，
于是无对数版本的主稿恰选这段分母。
于是 \(k/E^a\to\infty\) 对每个 \(a<3/2\) 成立，逐分母的右端却只有零频。
所以单凭上述局部输入无法推出 \(E^{5/4}\) 或线性门槛。
这里 \(\Lambda_q\) 随分母改变，且下一个
\(s=(2\pi i-\beta\tau_q)/(\beta+i c)\) 落在 \(\Re z>1\)，
没有 \(F\) 因子能消它。这个零频表示不能在整个右半平面延拓。
故本例不反驳完整的相容热谱假设，也未排除利用不同分母共用同一斜热谱来改进主稿。

## 4　复算

从项目根运行以下命令，仅用 Python 标准库，不写文件。

```sh
python3 -B math_tools/handoffs/2026-12-14/physical-chirpaudit106/check.py
```

脚本独立核验带外符号、尺度、极点恒等式的实虚两部和有限谱样本。
双曲正割保号、极点处的留数及整圈积分另作确定性数值对照。
本次核对得到 864 组带外相位、1253 组尺度、260 个覆盖中心、
774 组有理代入、8256 个外圆样本和 36 组实热谱。
双曲正割 Fourier 公式的最大绝对差为 \(2.22\times10^{-16}\)，
矩形留数积分的最大绝对差为 \(1.75\times10^{-11}\)。
用 \(1-e^{-x}=2e^{-x/2}\sinh(x/2)\) 避免小圆的相近数相减后，
可去奇点处 Cauchy 均值的最大相对差为 \(8.88\times10^{-16}\)。
解析延拓和无界能窗使用上文推导。
