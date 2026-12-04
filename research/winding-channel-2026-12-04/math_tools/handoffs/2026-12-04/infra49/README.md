# 换轴缝的有符号面能在原弱轨迹上保留完整指数因子

取十月实际四维基本表示 \(SU(2)\) 各向同性 Wilson 格，\(N=P/a\ge5,\ V=N^4\)，同一裸耦合为 \(v\)。普通时间闭合和末片交换空间轴 1、2 的闭合分别有配分 \(Z,Z_R\)。记 \(r=Z_R/Z\)、\(Z_\pm=(Z\pm Z_R)/2\)、\(h=Z_-/Z_+\)、\(G=-\log h\)、\(D=-\log r\)。下文的导数均保持这张格不变。真实有符号总面能为 \(D'=\sum_f(\langle P_f\rangle_0-\langle P_f\rangle_R)\)，\(P_f=\operatorname{ReTr} U_f/2\)。第 47 轮的恒等式给 \(\sinh G\,D'=\partial_v\log h\)。[原格作用与取极限次序](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L32) · [原扇区、首次接触与相质量判据](../mass47/README.md)

**对所有 \(1\le v\le e^N\)，真换轴缝的面能满足**

\[
 \boxed{\displaystyle
 |D'(v)|\ \le\ \frac{100V+\frac N{N-1}G(v)}{v\sinh G(v)} .}       \tag{1}
\]

**在原弱耦合轨迹，分子的单位格点费用还趋于零。** 记 \(\epsilon_v=v^{-1/80}\sqrt{\log v}\)。对每个实际固定物理周期 \(P\)，沿完整网格 \(a\downarrow0,\ v=\beta(P,a)\)，有

\[
 \boxed{\displaystyle
 \frac{v\sinh G}{V}|D'|
       =O\!\left(\epsilon_v+\frac{v}{N^{3/2}}\right),\qquad
 \frac vV\partial_v\log Z_\pm
       =-\frac92+O\!\left(\epsilon_v+\frac{v}{N^{3/2}}\right).}    \tag{2}
\]

常数对 \(P\ge P_0>0\) 的原周期一致。因此再取原无界周期子列，两个热扇区仍有同一每格点首项，包括热权极小的奇扇区。这里的投影压力按各自的 \(Z_\pm\) 归一。第 47 轮首次接触要比较 \(\partial_v\log h\) 与 \(kG\)。式 (1)–(2) 付出了全部 \(1/\sinh G\)，其余费用仍按细格点数计量。正的物理质量下界还需要将这项有符号余量压到接触尺度 \(k vG\)。[普通周期格的能量饱和与误差](../../../../scalar/equilibrium_energy.md) · [原裸系数渐近](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/ChallengeSpec.lean#L9-L20)

## 1　每个扇区的电、磁作用只付一次时间层自由能

空间有 \(B=3N^3\) 条边、同样多的空间基本面。令 \(A=\sum_{\rm spatial}(1-P_f)\in[0,2B]\)，\(M=e^{-vA/2}\)。取普通空间片概率 Haar 及完整 Gauss 投影。未归一的电卷积 \(D_{\rm el}\) 在每条边的最高权 \(j=0,1,\ldots\) 上有本征值

\[
 d_j(v)=2e^{-v}I_{j+1}(v)/v,\qquad
 t_j(v)=d_j/d_0=I_{j+1}/I_1 .
\]

边上的卷积先作张量积，再限制在 Gauss 空间。归一化电算子 \(E=d_0^{-B}D_{\rm el}\) 有 \(0<E\le I\)，归一化转移 \(T=MEM\)。\(R\) 同 \(M,E,T\) 对易，\(\Pi_\pm=(I\pm R)/2\)。记 \(\widehat Z_\pm(n)=\operatorname{Tr}\Pi_\pm T^n=d_0^{-Bn} Z_\pm(n)\)，此段 \(n\) 可独立于空间边长，目标为 \(n=N\)。[正 Wilson 转移](https://bib-pubdb1.desy.de/record/396349/files/7611148.pdf#page=7) · [基本表示角色系数](https://arxiv.org/pdf/0805.1163v2#page=7)

**单条原电边。** 对每个 \(j\ge0,v>0\)，

\[
                0\le v\,\partial_v\log t_j\le 2-\log t_j.           \tag{3}
\]

令 \(R_m=I_{m+1}/I_m\)。在 \([-1,1]\) 密度正比于 \(e^{vx}(1-x^2)^{m-1/2}\) 的律中，\(R_m\) 是 \(x\) 的均值，其导数为严格正方差。给定 \(|x|=z\)，此均值为 \(z\tanh(vz)\)。将 \(m\) 增一等于用递减的 \(1-z^2\) 改权，故 \(R_{m+1}\le R_m\)。递推式 \(1/R_m=(2m+2)/v+R_{m+1}\) 及 \(R_m'=1-R_m^2-(2m+1)R_m/v>0\) 给

\[
 \sqrt{v^2+(m+1)^2}-(m+1)\ \le v R_m\
       <\sqrt{v^2+(m+\tfrac12)^2}-(m+\tfrac12).
\]

于是 \(v\partial_v\log d_0=v(R_1-1)\ge-2\)，且
\(v\partial_v\log d_j=j-v+vR_{j+1}\le\sqrt{v^2+j^2}-v\)，末步用 \(x\mapsto\sqrt{v^2+x^2}\) 的 1-Lipschitz 性。另一方面 \(t_j=\prod_{m=1}^jR_m\) 递增于 \(v\)，并有

\[
 -\log t_j\ge\int_0^j\operatorname{arsinh}(x/v)\,dx
       \ge \sqrt{v^2+j^2}-v .
\]

第一步逐因子应用上式的上端，第二步可对 \(j\) 求导，用 \(\operatorname{arsinh}(y)\ge y/\sqrt{1+y^2}\)。这证得 (3)。[DLMF 积分表示](https://dlmf.nist.gov/10.32.E2) · [DLMF 递推及导数](https://dlmf.nist.gov/10.29)

取 \(\Pi\) 为任一奇偶扇区，写
\(\Lambda_\Pi=\log[\widehat Z_\Pi(n-1)/\widehat Z_\Pi(n)]\ge0\)。磁作用按正态 \(\Pi T^n/\widehat Z_\Pi(n)\) 读取。因 \(T=MEM\) 且 \(E\le I\)，有 \(T^{1/2}M^{-2}T^{1/2}\le I\)，故
\(\langle M^{-2}\rangle_{\rm mag}\le e^{\Lambda_\Pi}\)。
电表的概率由
\(\operatorname{Tr}[\Pi T^{n-1}M E\,{\bf1}_{\mathbf j} M]/\widehat Z_\Pi(n)\)
给出，其中 \({\bf1}_{\mathbf j}\) 为电表示的联合谱投影。以 \(e_{\mathbf j}=\prod_b t_{j_b}>0\) 记其本征值，逐项消去 \(e_{\mathbf j}\) 给
\(\langle e_{\mathbf j}^{-1}\rangle_{\rm el}
 =\operatorname{Tr}[\Pi T^{n-1}M^2]/\widehat Z_\Pi(n)\le e^{\Lambda_\Pi}\)。
两个对数 Jensen 不等式于是把 \(v\langle A\rangle_{\rm mag}\)、\(\langle-\log e_{\mathbf j}\rangle_{\rm el}\) 各自上控为 \(\Lambda_\Pi\)。直接对 \(n\) 个转移因子求导，磁乘子各给半份 \(A\)，电导数由 (3) 控制，得到

\[
 -\Lambda_\Pi\ \le\ \frac v n\partial_v\log\widehat Z_\Pi(n)
  =-v\langle A\rangle_{\rm mag}
      +\left\langle\sum_b v\partial_v\log t_{j_b}\right\rangle_{\rm el}
 \ \le\ 2B+\Lambda_\Pi .                                             \tag{4}
\]

对固定 \(v>0\)，Bessel 正项级数在紧耦合区间给出按表示次数的阶乘尾，允许在迹类中求导。逆电值的求和可先截断再单调取极限。两扇区的公共 \(d_0^{Bn}\) 在差中准确消失。因 \(n\mapsto\log\widehat Z_\Pi(n)\) 凸且 \(n\ge2\)，

\[
 |v\partial_v\log h|\le n(2B+\Lambda_++\Lambda_-),\qquad
 \Lambda_\Pi\le \frac{\log\widehat Z_\Pi(1)-\log\widehat Z_\Pi(n)}{n-1}.
                                                                    \tag{5}
\]

在 \(v\ge1\)，单边 Haar 球和高斯积分给
\(v^{-3/2}/24\le d_0\le4v^{-3/2}\)。原未归一单步核对角至多 1，故 \(\widehat Z_\Pi(1)\le d_0^{-B}\)。在 \(n=N\) 用第 48 轮树规配分下端，普通圆有

\[
 -\log\widehat Z(N)\le 3V+(3V+1)\log768+3V\log4+\tfrac32\log v .
\]

这里 \(BN=3V\)，所以每条自由电边的主对数恰好抵消。又有
\(-\log(\widehat Z_+\widehat Z_-)=-2\log\widehat Z+G+2\log(1+h)\)。
代入 (5)，用 \(N\ge5,\log v\le N\)，\(V\) 的总系数小于 91，式 (1) 留了余量。[树规 Haar 下端和单边积分](../seam48/README.md)

## 2　三次普通配分积分夹住两扇区的响应

写 \(q(v)=\log Z(v),\ q_\Pi(v)=\log Z_\Pi(v)\)，恢复实际未归一电核。对实数 \(u\)，

\[
                  F_\Pi(u)=q_\Pi(e^u)+9V e^u\quad\text{为凸函数}. \tag{6}
\]

用 Schatten 范数 \(\|D_{\rm el}^{1/2}M\Pi\|_{2N}^{2N}=Z_\Pi\)。将 \(D_{\rm el}\) 乘 \(e^{Bv}\)、\(M\) 乘 \(e^{Bv}\)。电乘子在任一表象上是 \(2I_{j+1}(v)/v\) 的边乘积，每一因子都是 \(v\) 的非负系数幂级数，在 \(u=\log v\) 上对数凸。磁乘子为 \(e^{v(B-A/2)}\)，逐配置同样对数凸。两个正乘子分别记作 \(D^*(u),M^*(u)\)。在 \(u=(1-\theta)u_0+\theta u_1\)，它们各自受两个端值的几何插值上控。对 \(D^{*1/2}M^*\) 可从左、右各乘一个收缩，故只需估计两份几何插值的乘积。对解析族

\[
 D^*(u_0)^{(1-z)/2}D^*(u_1)^{z/2}
 M^*(u_0)^{1-z}M^*(u_1)^z\,\Pi
\]

用三线定理。电的虚幂在乘积最左，磁的虚幂同 \(\Pi\) 对易并可置于最右，两条边界的 Schatten 范数恰是各自实端点的范数。可先在左侧保留有限个、对 \(R\) 不变的电通道截断，求得同一不等式，再在 Schatten 范数下收敛。总标量的对数为 \(3BNv=9Vv\)，即得 (6)。[Bessel 的正项幂级数](https://dlmf.nist.gov/10.25.E2) · [对称投影与整圆分解](https://arxiv.org/pdf/1012.2562#page=6)

两条凸函数同被 \(F_0(u)=q(e^u)+9V e^u\) 上控，其在 \(u\) 的两项亏损为 \(\log(1+h),\ G+\log(1+h)\)。以 \(u+s\) 的右割线界一条导数、以 \(u-s\) 的左割线界另一条，再交换两条，给每张格、每个 \(s>0,v>0\) 的有限测量式

\[
 |v\partial_v\log h|
 \ \le\
 \frac{q(ve^s)-2q(v)+q(ve^{-s})+18Vv(\cosh s-1)+G+2\log(1+h)}{s}.
                                                                    \tag{7}
\]

这三个 \(q\) 都属于原普通圆。在第 47 轮候选接触处可将 \(G\) 换成已给定的曲线值。若单独比较 \(q_\Pi\) 与 \(q\) 的导数，同一割线论证只付该扇区自己的亏损和普通压力在同区间的导数变化。

具体取 \(0<s\le1/2,\ N\ge(2v)^{1/20}\)，\(v\) 充分大。已有普通格能量定理在整个区间给
\(\partial_u q(e^u)=-(9/2)V+O(V\epsilon_v)\)。因此 (7) 的上端至多
\(C V\epsilon_v+C Vvs+(G+2\log2)/s\)。第 47 轮在任一正耦合得到 \(h\ge b_v e^{-NM_v}/16\)，其中 \(b_v=e^{-12v}/4,\ M_v=\log[2(8+4[(1+4/v)^4-1])/b_v]\)。故 \(v\ge1\) 时每张格有 \(G\le C N(1+v)\)。在原弱轨迹取 \(s=\sqrt{(G+2\log2)/(Vv)}\)，最终 \(s<1/2\)。最后两项除以 \(V\) 至多 \(C v/N^{3/2}\)。对两个 \(q_\Pi\) 用同一割线及普通能量定理，即得 (2)。实际 \(v\sim b\log(1/a)\) 对周期一致，\(N=P/a\) 给所述双层量词。全部几何下两扇区的导数在变耦合时均以同一个 \(N\) 计算。[第 47 轮原局部奇面给出的 \(G\) 上端](../mass47/README.md) · [普通有限格能量的量词](../../../../scalar/equilibrium_energy.md)

式 (1) 还给首次接触的有限格认证一个可直接用的步长。令 \(c=N/(N-1)\)，\(Y=G+100V/c\)。任意 \(1\le v,w\le e^N\)，有 \(Y(w)\ge Y(v)\exp[-c|\log(w/v)|]\)，交换两点也成立。因而测得 \(G\) 及其误差后，可以用这个下包络与已知接触曲线逐段比较，不用以仅知 \(|D'|=O(V/v)\) 的绝对斜率传播指数小的 \(D\)。同一近邻步可用 (5) 或 (7) 的原格实测上端进一步收紧。初始强耦合至 1 的部分仍可用适用于全部 \(v>0\) 的 (4)–(7)。

## 3　真正积掉半个原圆时的二阶矩

令 \(N\) 偶，\(m\) 步连续时间弧含换轴缝。把这条弧的全部内部链接及竖直边积分；两端的磁面权各半分。余下整条弧的普通概率不动，两边界片记作 \(X,Y\)。若 \(K_m\) 为真实未归一的 \(m\) 步 Gauss 核，则未归一权 \(W_m=K_m(X,RY)/K_m(X,Y)>0\) 为原直接换缝权关于余弧的条件期望，\(E_0W_m=r\)。当 \(m=N/2\)，普通端片密度恰为 \(K_m^2/Z\)。移位 \(Y\mapsto RY\) 保 Haar，得到

\[
 E_0 W_{N/2}^2=1,\qquad
 E_0(W_{N/2}-r)^2=1-r^2,\qquad
 \chi^2(\mu_R^{\rm 余弧}\Vert\mu_0^{\rm 余弧})
       =r^{-2}-1=\sinh(G/2)^{-2}.                                    \tag{8}
\]

加长积分弧时余弧信息递减，最后两项成为上界。对任何支撑在一段不超过半圆的原读者 \(F\)，把缝留在补弧，便有
\[
 |E_R F-E_0 F|\le\sqrt{\operatorname{Var}_0 F}/\sinh(G/2).
\]
这也适用于任一固定物理宽度的 \(F\) 及 \(P\) 无界、\(P\) 超过读者宽度两倍的子列。若该子列只知 \(r\ge r_*>0\)，就已能对余弧所有事件用 \(\mu_R(A)\le r_*^{-1}\sqrt{\mu_0(A)}\)。同一边数组上未经积分的两套全场律仍有第 48 轮的总变差结论。式 (8) 计算的是整个原半圆弧的积分；实际计算这些核的时间成本需要另估。[两个原半圆的端片 Hellinger 等式](../../../../scalar/local_thermal_curvature.md) · [原单步缝与全场重权](../seam48/README.md)

同一个积分也能直接测 (1) 左边的有符号量。令 \(S_H\) 为一条普通半弧的作用，端片磁面各计一半，\(s(X,Y)=E_0[S_H\mid X,Y]=-\partial_v\log K_{N/2}(X,Y)\)。归一向量 \(\psi=K_{N/2}/\sqrt Z\) 的导数为 \(-(s-E_0s)\psi\)。微分 \(r=\langle\psi,(I,R)\psi\rangle\)，再用给定两端的普通两臂独立同律，得到

\[
 D'=\frac{2}{r}\operatorname{Cov}_0(s,W_{N/2}),\qquad
 |D'|\le
 \frac{\sqrt{q''(v)-2E_0\operatorname{Var}_0(S_H\mid X,Y)}}{\sinh(G/2)} .
                                                                    \tag{9}
\]

根号内等于 \(4\operatorname{Var}_0 s\)。式 (9) 只用普通半圆的得分、条件方差及真缝权，保留协方差符号时为精确式；(1)–(2) 的第二个半指数来自电表示及两个热扇区的额外结构。

**小于半圆的反向核查。** 在 \(N^3\) 个空间格点各放独立公平两态自旋，单步时间核取 \(p_s(x,y)=(1+sxy)/2,\ 0<s<1\)。同样在时间闭合交换空间轴 1、2。有 \(J=(N^3-N^2)/2\) 个对调位置对，其余固定。记 \(a_1=s^m,\ b_1=s^{N-m},\ t=a_1b_1\)。一对位置的普通、换轴迹比以及真实权二矩 \(C\) 为

\[
 r_{\rm pair}=\frac{1+t^2}{(1+t)^2},\qquad
 C-1=\frac{4a_1(a_1-b_1)(1+a_1^2)(1-t)}
             {(1-a_1^2)^2(1+t)^2}.
\]

两式对四个初末自旋逐项求和即得。全空间为 \(r=r_{\rm pair}^J,\ E_0W_m^2=C^J\)。取固定物理周期，\(N=2^k,\ m=N/4,\ s=1-3k/N\) 且 \(k\) 充分大。则 \(s^N=e^{-3k+o(1)}\)，\(Jt\to0\)，\(Ja_1^2\to\infty\)，所以 \(r\to1\) 而四分之一圆的真实二矩趋于无穷。更一般地，任取 \(m/N\to\eta<1/2\) 的正比例，取 \(s=1-dk/N\)，\(3\log2<d<3\log2/(2\eta)\)，结论相同。此模型保留立方体、空间轴对调、逐项严格正的局部转移以及真实的两弧积分。单点是自旋，空间点之间独立。短于半圆的统一二矩在原相互作用 \(SU(2)\) 中需额外动力学信息。

## 复算与符号对照

从仓根运行下式。Python 标准库仅用整数及有理数作验证，不读取外部数据，不写文件。

~~~sh
python3 -B math_tools/handoffs/2026-12-04/infra49/check.py
~~~

程序用正项 Bessel 级数和独立连分式对照六个有理耦合、42 个正电通道，并给 (1) 的数值常数严格余量。第二个算例为开放空间的一只三维立方体、四格时间环的完整 \(\mathbb Z_2\) Wilson 作用。12 条空间边模去顶点规范后有 32 个轨道；六张空间面、每步的 12 张电面和每个独立规范变换均进入计算。普通、换轴两迹直接用正几何求和，磁、电导数还用全部 32 个闭边子集的 Walsh 通道独立重建。取 \(v=\log2\) 得

\[
 r=\frac{714078790167249653751991846409281}{714102732193271871858925000561729},
 \qquad -0.000094<D'<-0.000093,\qquad
                  -2.784<\partial_v\log h<-2.783 .
\]

这是一张有全磁作用的有限规范格，实际有符号总面能取负，不能以普遍单调性替代接触检验。同一格在 \(v=\log2,\log4,\log16\) 有全部精确有理矩阵，可逐扇区核对 (6) 的中点和 (7) 的两向导数界；此开放图的标量修正是 \(N(B_{\rm el}+2B_{\rm mag})v\)。程序另对独立两态场逐项核对 (8) 和不等长真弧的四点公式。四维基本表示 \(SU(2)\) 及增长体积的结论依赖正文推导。[有理复算](check.py)
