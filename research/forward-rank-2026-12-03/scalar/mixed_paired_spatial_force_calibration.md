# 二维原 Wilson 热圆上，单弦均力判据的连续校准

在真正的二维纯 \(SU(2)\) Wilson 周期格上，即使物理空间圆的电通量谱有正隙，使用最坏单边 staple 所得的密度上界，也可使均力判据在固定物理面积的细化中发散。对同一个均力平方改用真实 holonomy 条件分布的密度上界，则整条序列严格满足 **\(\mu<0.09250<0.11655\)**。直接在连续极限求积，后一个判据进一步给出 **\(\mu<0.056909\)**，真实两向相对熵属于 **\((0.0295430,0.0295526)\)**。[四维原判据](mixed_paired_spatial_block_entropy.md) · [相对熵与热纯度的关系](mixed_paired_fixed_anchor_entropy.md)

## 固定物理面积和最后一条空间弦

取空间周期 \(L=2m\)，时间周期 \(m=2k\)，半圈有 \(N=Lk=m^2\) 个电面。选所有偶数 \(m\ge6\)，裸耦合 \(\beta=11m^2/18\)。若格距 \(a=\ell/m\)，则空间、时间物理周长固定为 \(2\ell,\ell\)，半圆热核参数 \(\tau=N/(2\beta)=9/11\)。每面权为 \(\exp(\beta\,\mathrm{Re\,Tr} U_p/2)\)，用归一 Haar。粗细两个成员 \((m,\beta)=(6,22),(12,88)\) 与此前普通二维纯度计算完全相同。[此前两点的独立纯度认证](mixed_paired_free_arc_overlap.md) · [二维 \(SU(N)\) 的精确格角色展开](https://arxiv.org/abs/2110.05800) · [公开四维构造采用的 Wilson 积分约定](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Wilson/Law.lean#L24-L87)

在每张空间圆上先读生成树，只有最后一条弦能传递信息。给定树边，最后一条实际链接与空间圆 holonomy 之间只差已知的左右群乘。它们保持 Haar 和三球度量。积分真实电面后，按未归一角色 \(\chi_d\)（\(d\) 是表示维数）写两片的半圆传播核
\[
 b_d=\left(\frac{I_d(\beta)}{I_1(\beta)}\right)^N,\qquad
 K(x,y)=\sum_{d\ge1} b_d\,\chi_d(x)\chi_d(y),\qquad b_1=1.
\]
\(x,y\) 是整条空间圆 holonomy。树边均为独立 Haar 且与两端 holonomy 独立，可由链接到树边及一个回路乘积的换元直接验证。令 \(W(x)=\sum_d b_d^2\chi_d(x)^2\)、\(Z=\sum_d b_d^2\)。因两个反向半臂各给 \(K\)，有
\[
 J(x,y)=K(x,y)^2/Z,\qquad q(x)=W(x)/Z,\qquad p_x(y)=K(x,y)^2/W(x).
\]
在上轮四维判据的两种外场平均中，\(x\) 均以 \(q\,dx\) 分布。故唯一待测的强制 Haar 均力平方是
\[
 {\cal W}=\int q(x)\,dx\int dy\,
 \left|2\frac{\nabla_y K(x,y)}{K(x,y)}
             -\frac{\nabla W(y)}{W(y)}\right|^2 .
\]
给定 \(x\)，两个方向 KL 的和为 \(\int_0^1 \mathrm{Var}_{p_{x,\theta}}\log(p_x/q)\,d\theta\)，其中 \(p_{x,\theta}\propto p_x^\theta q^{1-\theta}\)。所以任一真实上界 \(C\ge\sup_{x,y,\theta}p_{x,\theta}(y)\) 都给 \(\mu\le C{\cal W}/3\)，由单位 \(S^3\) 的 Haar Poincaré 不等式得到。

对固定 \(d\)，Bessel 大参数展开给 \(b_d\to e^{-\tau(d^2-1)}\)。下节给对 \(d\) 一致的可和控制，故半圆核、其角导数及相关积分都趋于所写热核的连续值。第一非平凡表示在一个物理时间周期上的真空归一本征值为 \(e^{-6\tau}\)，固定空间圆上的物理通量谱隙为 **\(54/(11\ell)>0\)**。这个校准考察有限空间圆的二维精确谱。[Witten 的二维量子规范理论](https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-141/issue-1/On-quantum-gauge-theories-in-two-dimensions/cmp/1104248198.full) · [Bessel 渐近](https://dlmf.nist.gov/10.40.E1)

## 对整个细化序列的证书

令 \(R_j=I_{j+1}/I_j\)。对 \(x>0\)，其导数 \(1-R_j^2-(2j+1)R_j/x\) 为正，因为 \(R_j\) 是 \(S^{2j+1}\) 均匀分布的首坐标以 \(e^{xu}\) 倾斜后的均值，求导即方差。正根界与 \(1/R_j=2(j+1)/x+R_{j+1}\) 给
\[
 R_j<e^{-\operatorname{arsinh}((j+1/2)/x)},\qquad
 R_j>\frac{1}{(j+1/2)/x+\sqrt{1+((j+3/2)/x)^2}} .
\]
对任意 \(c>0\)，\(N\operatorname{arsinh}(c/N)\) 随 \(N\) 增大。取 \(N_0=36,\beta_0=22\) 代入前式的 \(j=1,2\)。用 \(\sqrt{1+s^2}\le1+s^2/2\) 即得全序列的有理上界 \(R_1(\beta)^N<P=0.087,\ R_j(\beta)^N<R=0.017\)（\(j\ge2\)）。由下界又有 \(b_2\ge\exp[-3\tau-25\tau^2/(2N)]>0.068\)。因此
\[
 .068<b_2<P,\qquad b_d\le P R^{d-2}\quad(d\ge2).
\]
这组界对连续极限也成立。[Bessel 的递推与导数](https://dlmf.nist.gov/10.29)

写 \(B=\sum_{d\ge2}d^2 b_d,\ B_2=\sum_{d\ge2}d^2 b_d^2\)，则 \(1-B\le K\le1+B,\ 1\le W\le1+B_2,\ \int K(x,y)dy=1\)。由于未归一插值密度正比于 \(K^{2\theta}W^{1-\theta}\)，其归一化有直接下端。若 \(2\theta\ge1\)，Jensen 给 \(\int K^{2\theta}\ge1\)。若 \(2\theta\le1\)，逐点有 \(K^{2\theta}\ge K(1+B)^{2\theta-1}\)。两段合起来，利用 \(B_2\le B\)，对所有 \(x,y,\theta\) 有
\[
 C_{\rm hol}=(1+B)^2\ \ge\ p_{x,\theta}(y),\qquad
 C_{\rm hol}<1.85430. \tag{1}
\]
原 staple 法在二维中已经只需两张电面，给 \(C_{\rm bare}=e^{2\beta}/z(2\beta)\)，其中 \(z(t)=2I_1(t)/t\)。这个上界随 \(\beta\) 增大且渐近于 \(\sqrt{\pi/2}(2\beta)^{3/2}\)。

为同时检验 \({\cal W}\) 的上下端，写 \(F=K-1=A+H,\ A=b_2\chi_2(x)\chi_2(y)\)，范数取 \(q(x)dx\,dy\)。用三球本征值 \(\lambda_d=d^2-1\) 和角色正交，若 \(w=1+B_2\)，则可取
\[
 G^2=w\sum_{d\ge2}\lambda_d b_d^2\ge\|\nabla F\|^2,\qquad
 G_*^2=w\sum_{d\ge3}\lambda_d b_d^2\ge\|\nabla H\|^2 .
\]
对 \(u=\chi_2\)，有 \(\int u^2=1,\ \int u^4=2,\ |\nabla u|^2=4-u^2\)。故 \(\|A\nabla A\|\le2\sqrt w\,b_2^2\)，\(\|\nabla A\|\ge b_2\sqrt{3/Z}\)。将 \(F\nabla F=A\nabla A+H\nabla F+A\nabla H\) 分开，得到
\[
 M=2\sqrt w\,b_2^2+\left(\sum_{d\ge3}d^2 b_d\right)G+4b_2 G_*
 \ \ge\ \|F\nabla F\|,\qquad
 D_W=2\sqrt2\,b_2^2+2\sum_{d\ge3}d^2b_d^2\ \ge\ \|\nabla W\|_{L^2(dy)} .
\]
现在 \(2\nabla K/K=2\nabla F-2F\nabla F/(1+F)\)。令 \(D=2M/(1-B)+D_W\)，则
\[
 2b_2\sqrt{3/Z}-2G_*-D\ \le\sqrt{\mathcal W}\le2G+D .
\]
各和代入上述几何尾，保证 **\(0.02113<{\cal W}<0.14964\)**。所以式 (1) 对所有偶数 \(m\ge6\) 及连续极限给 \(\mu<0.09250\)，线性纯度下界 \(p_m\ge1-\mu/2>0.95375\)。另一方面，\(C_{\rm bare}\ge e^{44}/z(44)>368.96\)，故 \(C_{\rm bare}{\cal W}/3>2.59\) 从最粗格就已失去辨别力，细化时至少与 \(\beta^{3/2}\) 同阶发散。由于 \({\cal W}\) 有固定正极限，其发散阶正是 \(\beta^{3/2}\)。

## 真实熵、均力判据与普通热纯度的独立数值

用上述实际 \(b_d\) 对每个格及连续热核单独作区间积分。真正两向相对熵和纯度由不同积分或谱和给出，
\[
 \mu=2\iint(J(x,y)-q(x)q(y))\log K(x,y)\,dxdy,\qquad
 p_m=\frac{\sum_d b_d^4}{(\sum_d b_d^2)^2}.
\]
下表是向外取整的严格区间。\(C_{\rm hol}{\cal W}/3\) 和 \(C_{\rm bare}{\cal W}/3\) 均是同一真实 \(\mu\) 的上界。

| \(m,\beta\) | \(\mathcal W\) | 真实 \(\mu\) | \(C_{\rm hol}{\cal W}/3\) | \(C_{\rm bare}{\cal W}/3\) | 普通 \(p_m\) |
| --- | --- | --- | --- | --- | --- |
| \(6,22\) | \((.0823504,.0825019)\) | \((.0263917,.0264013)\) | \((.0489992,.0490894)\) | \((10.1280,10.1468)\) | \((.98698288,.98698289)\) |
| \(12,88\) | \((.0899481,.0900996)\) | \((.0287269,.0287365)\) | \((.0547542,.0548465)\) | \((87.9281,88.0762)\) | \((.98584868,.98584869)\) |
| 固定面积连续极限 | \((.0926138,.0927653)\) | \((.0295430,.0295526)\) | \((.0568155,.0569085)\) | 发散 | \((.98545299,.98545300)\) |

复算使用三球 Haar 径向变量 \(y=\cos\theta\) 的 63 点 Gauss–Chebyshev 第二类求积，在两变量上分别精确到 125 次。保留前五个角色，节点以倍角、半角的向外区间产生。为控制求积误差，对 \(F=K-1\) 的逆分母作 13 阶几何展开，对 \(W-1\) 的逆分母作 5 阶展开，\(\log K\) 作 24 阶展开，并保留 \(d>5\) 的事先几何尾。均力积分中角导数平方由 \(1-y^2\) 乘普通导数平方给出。所得参考多项式在首变量最高 120 次、次变量最高 112 次，熵的参考多项式各最高 104 次。正求积权的总和为一，所以真实积分与有限角色节点读数之差至多是两边相对同一参考多项式的一致误差之和。程序分别给 \({\cal W}\) 和 \(\mu\) 的绝对余量 \(7.571\times10^{-5}\) 和 \(4.766\times10^{-6}\)。另以独立 81 点径向求积和 16 个角色核对，三点的实际熵数值约为 0.02639650、0.02873173、0.02954778。

从项目根目录运行 **python3 -B scalar/mixed_paired_spatial_force_calibration.py**。此例定位了四维弱裸耦合路线中的一项可避免损失，即积分掉其余场以后仍以全部邻接 staple 同时取极值来约束插值密度。四维各已读空间块是否允许足够小的真实条件密度上界和均力平方，仍需在其本身的普通热圆上研究。[全部区间与序列证明复算](mixed_paired_spatial_force_calibration.py)
