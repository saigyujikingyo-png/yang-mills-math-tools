# 第二十一轮　用一条共享边的 23 阶球谐区分两个传播列

## 1　付清的三个量

沿用[普通轴时间规](seed19-sources.md)和[相邻片七边积分](seed20-proof.md)的四维各向同性纯 SU(2) Wilson 律。取空间三周期各至少 4 的时间真空，或无限格任一平移不变 Gibbs 律。两个耦合为 \(2.299188,2.510363\)。同起点两面半迹 \(t=P_{xz},u=P_{yz}\)，\(v=\operatorname{sgn}(t-u)\)，\(C_j=(v,P^jv)\)。记 \(X_i\) 为时间规第 i 片，\(F\) 为两面共用的七条边，
\[
 \mathcal R=\sigma(X_{i<0},X_0|_{F^c}),\qquad
 m=aPv+bP^2v,\qquad c=2\cdot10^{-7}.
\]

* 一步相关满足 \(C_1>c\)。有一个明确的过去试词 G，只读片 0 的 F 和碰 F 的磁面、片 \(-1\) 的 F，在原变量下还有搬运到片 0 的时间键。G 的分子是总次数 92 的多项式，分母是已知有限条件权。对任意复系数，\(L=\operatorname{span}\{v,G\}\) 在原场平方范数中满足
\[
             \|\Pi_L m\|^2\ \ge\ 2\cdot10^{-250}(|a|^2+|b|^2)
                          \ \ge\ 10^{-250}\|m\|^2.                  \tag{1}
\]
* 给定全部过去和中央七边外部，几乎处处同时对 \(|a|\ge c |b|\) 有
\[
        \operatorname{Var}(m\mid\mathcal R)
              \ \ge\ 10^{-250}(|a|^2+|b|^2).                        \tag{2}
\]
这允许逐外场选择系数。尤其取 \(m=P^2v-\rho Pv\)，可用 \(\rho=C_2/C_1\) 或 \(\rho=C_3/C_2\)，均在 \([C_1,1]\) 内。前者正交 v，后者正交 Pv。任意只读 \(\mathcal R\) 的旧预测都可扣除。对确定系数，由全方差也给出只给定 \(X_0|_{F^c}\) 的相同下端，以及 \((m,(I-P^2)m)\ge E\operatorname{Var}(m\mid\mathcal R)\)。
* 同一试词按键反射计成本时，对每个 \(c\le\rho\le1,\ f=(P-\rho)v\)，有
\[
                   (f,P f)>10^{-111},\qquad \|P f\|^2>10^{-222}.  \tag{3}
\]

式 (1) 使用两片过去。将 G 换成 \(E[G\mid X_0]\) 仍有相同下端，因为配对不变且投影收缩，但这个中央条件均值一般没有已知有限支架。式 (2) 是释放七边的条件损失。对全部系数组合的条件损失可见[更大一圈的递推](../propagated-cut/BLOCK.md)。这里的下端适于核查严格非零性，数值极小。没有由此推出晚阶共同余量、连续 Ward 源匹配或质量隙。

## 2　直接对一个有限多项式取逆

写 \(q\) 为共用 z 边，\(A,B\) 为同端点的两条三边旁路，方向均从原点到 \(e_z\)。单位四元数的欧氏内积给
\[
       t=q\cdot A,\quad u=q\cdot B,\quad d=(A-B)/2,\quad
       r=|d|,\quad e=d/r,\qquad v=\operatorname{sgn}(q\cdot e).
\]
零长度时下式按多项式取零。用第二类 Chebyshev 多项式 \(U_j\)，固定 \(n=23,N=n+1=24\)，取
\[
 h=(-1)^{(n-1)/2}r^n U_n(q\cdot e).
\]
在单位球面上它是两个向量 q,d 中各 n 次的齐次调和式，具体将 \(r^n\) 换成 \((|q|r)^n\)，内积除以 \(|q|r\) 后展开即可。因 \(d\cdot(A+B)=0\)，两张所选磁面在共享边上只产生横向场。这使截面位置固定且角积分的下端较好。

记 \(Z(s)=\int\exp(sx_0)\,dx\)，Haar 均归一。设
\[
 b_j(s)=\sum_{k\ge0}\frac{(s/2)^{j+2k}}{k!(j+k+1)!},\qquad
 \ell_j(s)=b_j(s)/Z(s),\qquad Z=b_0.
\]
一边上 \(\exp(\beta x\cdot y)/Z(\beta)\) 的 j 次球谐乘子为 \(\ell_j(\beta)\)，由特征标角积分即得。相邻乘子比 \(\ell_{j+1}/\ell_j=I_{j+2}/I_{j+1}\) 是 \(S^{2j+3}\) 上以 \(\exp(sx_0)\) 倾斜的坐标均值，展开球面积分即可验证。其导数为方差，值在 \([0,1)\)，所以 \(\ell_j\) 随 s 非降、随 j 非增。

设 K 为 F 上七个归一电核之积。给定第 0、1 片 F 以外的所有场，记 \(x=X_0^F,y=X_1^F\)。相邻两片的条件权为
\[
      p_-(x)p_+(y)K(x,y)/W.
\]
每个 p 都是删掉中间七个电面后、只取相应一侧触及 F 的作用、相对七边 Haar 单独归一的概率密度。\(p_-\) 由 \(\mathcal R\) 决定。定义
\[
              H=K^{-1}h,\qquad G=H(x)/p_-(x).                       \tag{4}
\]
只需在有限球谐子空间内取逆。对任何不读 x 的 Y，条件配对恰为
\[
              E[G Y\mid\text{外}]=W^{-1}\int h(y)Y p_+(y)\,dy.    \tag{5}
\]
因此无需取逆含 \(Kp_-\) 的乘积。目标是比较同一右侧权下的两个响应，式 (5) 没有宣称 \(E[G\mid\text{未来}]=h(y)\)。试词在时间无关的各顶点规变下不变，交换 x、y 空间轴时变号。

## 3　双侧积分改善一步相关

令 \(S=5\beta\)，
\[
 T=\sum_{j\ge0}(j+1)^2\ell_j(\beta)\ell_j(S)^2,\qquad
 T_1=\frac{Z(6\beta)}{Z(\beta)Z(5\beta)}.
\]
有 \(W\le T^7\)，以及固定 x 时 \(\int K(x,y)p_+(y)\,dy\le T_1^7\)。第二式见[前轮单侧上端](seed20-proof.md)。第一式在乘积律 \(p_-\otimes p_+\) 下同时积一对同名边。给定其余边，两边独立、线性场模各至多 S。展开电核，各项系数 \((j+1)\ell_j(\beta)\) 乘 \(U_j\)，再积两边额外乘各自的球谐乘子。用 \(|U_j|\le j+1\) 得 T。对其余六个因子反复用原乘积律的条件期望即可，不要求删边后的边缘仍有同样的局部作用。

两项一维下端如下。给定 \(p_+\) 中除共享 q 之外的变量，场为 \(H_q\)，取
\[
 A_0=H_q\cdot e,\quad D=|H_q-A_0e|,\qquad
 X_*=\frac{4(S\cosh S-\sinh S)}{\pi S^3 Z(S)} .
\]
则 \(E[|q\cdot e|\mid\text{其余}]\ge X_*\)。在 \(z=|q\cdot e|\in[0,1]\) 上，密度正比于
\(\sqrt{1-z^2}\cosh(A_0z)\operatorname{sinhc}(D\sqrt{1-z^2})\)，其中 \(\operatorname{sinhc}(w)=\sinh(w)/w\)。相对 \(A_0=0,D=S\) 的密度比非降，因为 \(w\coth w\) 递增。直接积分该比较律得 \(X_*\)。

在两条旁路上各取外侧的 z 边，二者不共面。给定其余边，A、B 是独立的球面指数倾斜，模各至多 S。令 \(E_{S,\parallel}\) 表示两个独立球面变量的场同向、模均为 S 时的积分。对任一正幂 k，
\[
 E_{p_+} r^k\ge R_k:= E_{S,\parallel}\!\left[\left((1-A\cdot B)/2\right)^{k/2}\right].                   \tag{6}
\]
说明如下。将 A、B 的场模记作 \(s_1,s_2\)，则 \(AB^{-1}\) 的密度正比于 \(Z(\sqrt{s_1^2+s_2^2+2s_1s_2\,z\cdot z_*})\)，\(z_*\) 是两个场方向的群商。它对自身中心径向递减，每个以单位元为心的球帽质量在 \(z_*=1\) 最大，由层饼及两个同心球帽实现交集体积上端即得。已同向时固定 B 的倾斜，\(E_B\!\left[\left((1-A\cdot B)/2\right)^{k/2}\right]\)随 A 沿共同轴的坐标递减。可用交换两个 A 方向的超平面反射，把 B 的积分在两半配对，较靠共同轴的一侧密度更大。再增大 A 的倾斜模，此期望不增。B 同理。

令 \(p=N/2\)。用球面特征标正交得到两份可算的式子
\[
 \begin{split}
 R_1&=\frac2\pi\sum_{j\ge0}(j+1)\ell_j(S)^2
       \left(\frac1{1-4j^2}-\frac1{1-4(j+2)^2}\right),\\
 R_N&=\sum_{j=0}^{p}
 \frac{(-1)^j(j+1)^2(2p+2)!\,\ell_j(S)^2}
      {4^p(p+1)(p-j)!(p+j+2)!}.
 \end{split}                                                       \tag{7}
\]
第一行展开 \(\sin(\theta/2)\)，对 \(j\ge1\) 的系数全负。乘 \(j+1\) 后仍绝对可和，故可在单位元代入，不带乘子时总和为零。第二行反复用 \(2tU_j=U_{j+1}+U_{j-1}\)，\(U_{-1}=0\)。

对 \(g=t-u\)，用过去词 \(g(x)/p_-(x)\) 的键反射 Cauchy。因 \(Kg=\ell_1(\beta)^4 g,\ \int g^2=1/2\)，前轮双侧公式给
\[
             C_1\ge 2\ell_1(\beta)^4(2X_*R_1)^2/T^7>2\cdot10^{-7}.
                                                                    \tag{8}
\]
脚本中 T 的和截到 16，尾部以 \(\ell_j(S)\le1\) 及在单位元求和封闭。\(R_1\) 的负尾用 \(\ell_{17}(S)^2\) 和无乘子时的负系数总量上界。

## 4　共享边角积分，带符号与不带符号

在 \(p_+\) 中给定其余六边。令 \(s=|H_q|\)，则
\[
 H_q=C+\beta(A+B),\qquad |C|\le3\beta,\qquad
 |A_0|\le3\beta<7.54,\quad s\le5\beta<12.552.
\]
以下两个积分相对 q 的归一 Haar，仍未除以 \(Z(s)\)。写 \(U=(-1)^{(n-1)/2}U_n(q\cdot e)\)。要用的是
\[
 \int Uv\,e^{H_q\cdot q}dq\ge\operatorname{sinhc}(D)/N,\qquad
 \left|\int U\,e^{H_q\cdot q}dq\right|
       \le \epsilon\,\operatorname{sinhc}(D)/N,\quad
 \epsilon=5\cdot10^{-8}.                                           \tag{9}
\]

**第一式。** 写 \(q=(\sin\alpha,\cos\alpha\,\omega)\)，\(\omega\in S^2\)，\(B_0=H_{q,\perp}\cdot\omega\)。此时 \(U=\sin(N\alpha)/\cos\alpha\)。配对正负 \(\alpha\) 及 \(\omega\)，第一积分是以下表达式对 \(\omega\) 与 \(a=\pm A_0\) 的平均
\[
 \frac2\pi\Im\int_0^\pi e^{iN z}\cos z\,
                      e^{a\sin z+B_0\cos z}\,dz.
\]
将路径上移 \(Y=1.4\)。两条竖边给
\[
 \frac4\pi\int_0^Y e^{-Ny}\cosh y\cosh(B_0\cosh y)
                                      \cos(a\sinh y)\,dy .
\]
除以 \(\cosh B_0\) 后，去掉 \(4/\pi\)，在 \(0\le y\le.4\) 利用
\(\cosh y\le1.082,\ \sinh y\le1.028y,\ 12.552(\cosh y-1)\le2.6y\)。
余弦以 \(1-a^2\sinh^2 y/2\) 下控，正项的权至少一，误差项用
\(\cosh(B_0\cosh y)/\cosh B_0\le e^{12.552(\cosh y-1)}\)。
在 \([.4,Y]\)，凸函数 \(-Ny+12.552(\cosh y-1)\) 的指数在两端均小于 \(1/5000\)。因此竖边合计除以 \(\cosh B_0\) 至少为
\[
 \frac4\pi\left(\frac{1-10^{-4}}{24}
      -\frac{1.082(1.028\cdot7.54)^2}{(24-2.6)^3}
      -\frac{2.151}{5000}\right).
\]
横边绝对值至多 \(4\cdot2.151 e^{-NY}I_0(L)\)，其中
\(L=12.552\cdot2.151\)，因为可把非负模积分扩到整圆，\(I_0\) 是圆上的指数平均。由 \(\cos t\le1-2t^2/\pi^2\) 于 \([-\pi,\pi]\)，
\(I_0(L)\le e^L\sqrt{\pi/(8L)}\le e^L/8\)，且 \(e^{L-NY}<1/730\)。
从竖边扣去 \(2.151/(2\cdot730)\) 后仍大于 \(1/24\)。最后 \(E_\omega\cosh B_0=\operatorname{sinhc}(D)\)。

**第二式。** 球谐积分的绝对值是 \(b_n(s)|U_n(A_0/s)|\)，至多 \(b_n(s)\min(N,s/D)\)，零点按连续极限。取 \(B_*=2.511,\ t_*=s/B_*\)。横场几何给
\[
 D^2/B_*^2\ge
 \begin{cases}
 0 & t_*\le3,\\
 t_*^2-9 & 3\le t_*\le\sqrt{13},\\
 (t_*^2-5)^2/16 & \sqrt{13}\le t_*\le5.
 \end{cases}
\]
末段先有 \(D\ge2B_*\)，再用 \(A_0^2+(D-2B_*)^2\le9B_*^2\)。在 \([3,5]\) 取宽 \(1/50\) 的 100 小段。以左端得 \(D^2\) 下端 d，以右端得 s 上端 w。置 \(L_d=\sum_{j=0}^{23}d^j/(2j+1)!\)。逐段有
\[
 N^2 b_n(w)<\epsilon L_d\quad\text{或}\quad
           (N w b_n(w))^2<d(\epsilon L_d)^2 .
\]
首段 \(t_*\le3\) 直接用第一种。脚本全用有理数及正项尾界，未从格点值插值。

因 \(Z(s)\le Z(3\beta)\operatorname{sinhc}(D)\)（先给定 \(q\cdot e\) 积其余角度），又 \(r^n\ge r^N\)，由 (6)、(9) 得到逐外场的同分母比较
\[
 M_+=\int h v\,p_+\ge\mu:=R_N/[N Z(3\beta)]>2\cdot10^{-9},
       \qquad \left|\int h\,p_+\right|\le\epsilon M_+.             \tag{10}
\]

## 5　反卷积的精确平方成本及三个结论

把 \(h\) 按旁路 A、B 的齐次次数拆为 \(h_j,\ 0\le j\le n\)，次数为 \(j,n-j\)。因原式在 d 调和，各分量在 A、B 分别调和。在每一条旁路的三条链接上分别是同阶球谐，因固定另两条后的群乘和取逆都是正交变换。在 q 上均为 n 次。故
\[
 \ell^{[j]}=\ell_n(\beta)\ell_j(\beta)^3\ell_{n-j}(\beta)^3,\quad
 H=\sum_j h_j/\ell^{[j]},\quad
 w_j=\|h_j\|_{\mathrm{Haar}}^2=
       \frac{\binom nj\binom{n+1}j}{4^n(j+1)},\quad
 B_k=\sum_j w_j/(\ell^{[j]})^k .
\]
核对 \(w_j\) 时先在 q 积平方，再在独立 Haar 的 A、B 积
\(4^{-n}|aA-bB|^{2n}\)。取 \(a^{2j}b^{2n-2j}\) 系数，用
\(E(A\cdot B)^{2l}=(2l)!/[4^l l!(l+1)!]\) 即得。各分量正交。
于是 \(\int H^2=B_2,\ \int H h=B_1\)。

有 \(1/p_-\le J:=e^{27\beta}Z(5\beta)Z(4\beta)^4Z(3\beta)^2\)。
七边触及 20 个空间面和 7 个过去电面。先在 q 积掉相接五项，再在两根外侧 z 边各积四项，之后在两条 x 边各积四项，最后两条 y 边各积三项。逐次用线性场的模长上界控制归一量，未归一权本身至少 \(e^{-27\beta}\)。

记 \(D_{\mathcal R}=E[1/W\mid\mathcal R]\ge T^{-7}\)，
\(A_{\mathcal R}=E[Gv(X_1)\mid\mathcal R]\)。由 (5)、(10) 和单侧电核上界，
\[
 \begin{split}
 A_{\mathcal R}&\ge\mu D_{\mathcal R},\\
 |E[G\mid\mathcal R]|,\ |E[G v(X_2)\mid\mathcal R]|
                               &\le\epsilon A_{\mathcal R},\\
 E[G^2\mid\mathcal R]&\le T_1^7 J B_2 D_{\mathcal R}.
 \end{split}                                                       \tag{11}
\]
尤其令 \(V=T^7 T_1^7 J B_2/\mu^2\)，则条件或无条件下都有
\(E[G^2]/E[Gv(X_1)]^2\le V\)，无条件版本直接把 (11) 三行各自平均。

令 \(q_* = E[Gv(X_2)]/E[Gv(X_1)],\ \rho_*=C_2/C_1\)。
按整片 Markov 性，过去词与 \(P^i v\) 的配对可用 \(v(X_i)\)。
设 \(S_L=\|\Pi_Lm\|^2\)，则
\[
 |a+b\rho_*|\le \sqrt{S_L}/c,\qquad
 |a+b q_*|\le\sqrt{V S_L}.
\]
两斜率至少相差 \(c-\epsilon\)，故
\[
 |a|^2+|b|^2\le
 \left(2/c^2+6(V+1/c^2)/(c-\epsilon)^2\right)S_L.
\]
括号的倒数超过 \(2\cdot10^{-250}\)，即 (1)。

条件化时对 \(G-E[G\mid\mathcal R]\) 用相同 Markov 配对。扣除任一外部预测后，绝对协方差仍至少为
\[
 [(1-\epsilon)|a|-2\epsilon|b|] A_{\mathcal R}
 \ \ge\ 9\cdot10^{-8}\sqrt{|a|^2+|b|^2}\,A_{\mathcal R}
                   \qquad(|a|\ge c |b|).
\]
条件 Cauchy 付 \((9\cdot10^{-8})^2/V>10^{-250}\)，得到 (2)。

键反射中，给定外部时 \(E[G\Theta G\mid\text{外}]=B_1/W\)。
对过去的 G 与片 1 的 \(f\) 用反射 Cauchy，**先积外场**，有
\[
 (f,Pf)\ge \frac{(c-\epsilon)^2\mu^2}{T^7 B_1}>10^{-111}.
\]
这里 \(E[Gf(X_1)]=E[Gv(X_2)]-\rho E[Gv(X_1)]\)。由 \(\|P-\rho\|\le1,\ \|v\|=1\) 再用普通 Cauchy 即得 (3)。

## 6　反向检查与复算

二元边 \(x,y=\pm1\)，参考均匀，\(K=1+xy/2,\ p_-=1+3x/4,\ p_+=1,\ h(y)=y\)。
取逆得到 \(H=2x\)。若省去 (4) 的分母，先积 x 后得到 \(y+3/2\)，常数泄漏比主项还大。正确权给 y。该例只核查条件核的归一，不代替 Wilson 的角估计。

从项目根运行，仅 Python 3 标准库，不写文件。

    python3 -B math_tools/handoffs/2026-12-03/corner-team/seed21-explore.py

| \(\beta\) | \(C_1\) 下端 | \(\mu\) 下端 | (2) 系数下端 | (3) 首项下端 |
|---:|---:|---:|---:|---:|
| 2.299188 | \(4.01\cdot10^{-7}\) | \(7.40\cdot10^{-9}\) | \(6.39\cdot10^{-250}\) | \(1.67\cdot10^{-111}\) |
| 2.510363 | \(2.09\cdot10^{-7}\) | \(2.14\cdot10^{-9}\) | \(1.53\cdot10^{-249}\) | \(1.45\cdot10^{-109}\) |

表中下舍数字来自有理包围。七边共面计数、反卷积扇区、角积分余量、场区间、两组平方成本与反向例分别复算。只改用较大的 \(\beta\) 统算代价会漏掉小耦合处更昂贵的高次逆乘子，故两行分开。
