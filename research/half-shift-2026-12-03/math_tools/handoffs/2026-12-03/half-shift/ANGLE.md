# 四个实际角点，保持完整两臂

取一种固定 33 应力分量，可有共同的横向导数。使用 [正壳和同相条件](../quarter-plane/SHELL.md)。写 \(D(T)=\int e^{-TE}\,d\mu\) 为未作角差的正能反射平方，m 为该正谱的下端，\(d\mu=d\nu(M)du,\ E=M\cosh u,\ p=M\sinh u\)。常值与正谱分开。下文的角差自动消去常值，无需知道其数值。空间平移 \(L=s\sqrt T\)，\(s>0\)。每次按项目规定先对固定 T 的有限布局匹配再取晚时。

## 1　原格可读的短表

取任意固定 \(h>0\)、正奇整数 r，\(\theta=2h/T\)。取充分大 T 使角点都在开正时间侧。第 j 个插入的位置和系数为
\[
 (t_j,x_j)=\tfrac T2\big(\cos((r-2j)\theta),\sin((r-2j)\theta)\big),
 \qquad a_j=(-1)^j\binom rj,\quad 0\le j\le r.
\]
读 \(O_r=\sum a_j Z(t_j,x_j)\)。r=3 时只用四点，系数为 \(1,-3,3,-1\)，横向位移趋于 \(3h,h,-h,-3h\)。两种时间位置之差约 \(8h^2/T\)。不可把两时距事先压成同一时距。格上先取固定物理点小涂抹，左右按真实镜像配对，保留所有标签、相对混合及时间差异。无需在原格作复角旋转。

令 \(F_r=E[O_r\mid Y]\)，\(D_r=E|F_r|^2=\operatorname{Re}E[\overline{\theta_t O_r}O_r]\)。在旧域 A 与其平移 \(A_L\) 中，两张时间墙都只读同一个闭负半盒，两个空间边界一同平移。任何 \(A_L\) 可测联合词 g 的原行是
\[
        2\operatorname{Re}E[\bar g O_r]-E|g|^2\ge p_*D_r .           \tag{5}
\]
可把 O 用两臂平均替代，分母仍为交乘。所有量先对同一离散布局和配分计算。不能把 \(D_r\) 换为单臂二矩、未差分 D 或单独一个点的平方。

在未平移的 A，任何旧域词 g 都有 \(\langle g,\theta_x g\rangle\ge0\)。因 \(F_r\) 为 x 奇，
\(2|\langle g,F_r\rangle|\le\|g-\theta_xg\|\|F_r\|\le\sqrt2\|g\|\|F_r\|\)。
所以此时可见平方至多 \(D_r/2\)。该有限格事实也见同期 boost-prefix/PROJECT。下文给出平移后严格可检验的上端。

## 2　质量阈值和小分母

记 \(\varphi,\Phi\) 为标准正态密度和分布函数，
\[
 G_r(z)=\frac{\int_{-\infty}^z y^{2r}\varphi(y)dy}{(2r-1)!!}.
\]
对任何固定奇 r，令 \(p_L=\|P_{A_L}F_r\|^2/D_r\)。按每一布局的原极限聚点取值，有
\[
 \boxed{\ \limsup_{T\to\infty} p_L\le G_r(2s\sqrt m),\qquad
  \lim_{T\to\infty}\frac{T^rD_r(T)}{(4h^2)^r(2r-1)!!D(T)}=m^r.\ }    \tag{6}
\]
这两式对 \(m=0\) 分别给 \(1/2\) 和 0。若沿任意无界 T 子列，(5) 在规定极限后成立，允许左侧短缺 \(o(D_r)\)，且 \(p_*>1/2\)，则在 Ward 覆盖和相支撑条件下
\[
                  \Delta_\xi\ge\frac{[G_r^{-1}(p_*)]^2}{8s^2}.        \tag{7}
\]
例如 \(r=3,\ p_*=11/20\) 得 \(\Delta_\xi s^2>0.3541\)，\(r=1\) 得 \(>0.0730\)。[gate.py](gate.py) 用有理积分夹住阈值。只能在各自源的真实分母上使用这两个数。改变 r 也改变 g、统计误差和所需原场输入。实际 Wilson 行尚未付。

## 3　正质量分支和原分母

快度 Fourier 约定为 \(e^{-i\omega u}\)。设 \(f_T=e^{-TE/2}\)，在每个 M 上写
\[
 B_T=(2h/\sqrt T)^{-r}\sum_{j=0}^r a_j e^{-TM\cosh(u-i(r-2j)\theta)/2}.
\]
时间向量是 \(B_T\) 去掉前面共同放大的因子。它的傅里叶像为 \((2\sinh(\theta\omega)/(2h/\sqrt T))^r\widehat f_T\)。每个非零质量标签都有 \(\widehat f_T\) 的非零平方积分，因此正谱非空即 \(D_r>0\)。

按 \(f_T^2 d\mu/D(T)\) 改权，记 \(y=\sqrt T p\)。有 \(E\to m\) 依概率收敛。固定实 z 和 c，充分大 T 满足
\[
 \mathbb E_T e^{zy+cE}=\frac{D(\sqrt{(T-c)^2-z^2 T})}{D(T)}
              \longrightarrow \exp((c+z^2/2)m).
\]
这是整条真实快度线的平移，右边极限用任一正缓冲及 Laplace 倾斜。因而 \(y\Rightarrow N(0,m)\)，任意固定的多项式乘线性指数都有所需一致可积性。

令
\[
 H_r(y,E)=\left.\partial_z^r e^{iyz+Ez^2}\right|_{z=0}.
\]
由 \(r\) 次中心差的积分形式，\(B_T/f_T\) 在 \((E,y)\) 的紧集上一致趋 \(H_r(y,E)\)。确实差分步长为 \(h/\sqrt T\)，被差分的函数是
\[
 \exp\!\left(\tfrac T2 E(1-\cos(2z/\sqrt T))+
                    \tfrac i2\sqrt T\,y\sin(2z/\sqrt T)\right).
\]
在该小区间，固定阶导数绝对值不超过
\(C_{r,h}(1+E+|y|)^r e^{C_{r,h} E/T}\)。期望极限因此成立。对 \(Y\sim N(0,m)\) 有
\[
 \mathbb E|H_r(Y,m)|^2=(2r-1)!!m^r .
\]
这是从 \(\mathbb E e^{iY(z-w)+m(z^2+w^2)}=e^{m(z+w)^2/2}\) 取两个 r 阶导数。此步对 \(m=0\) 也成立，证明了 (6) 的第二式。

若 \(m>0\)，考察 \(e^{-is\sqrt T p}B_T\) 的快度频率除 \(\sqrt T\) 的概率律。在自相关里向两侧各移 \(v=t/(2\sqrt T)\)。原两份指数和相位给
\(\exp(-T(\cosh v-1)E-2i s\sqrt T\sinh v\,E)\)。两份多项式的 y 改为 \(y\cosh v\pm\sqrt T E\sinh v\)，故极限特征函数为
\[
 e^{-mst i-mt^2/8}
 \frac{E[\overline{H_r(Y-mt/2,m)}H_r(Y+mt/2,m)]}{(2r-1)!!m^r}.
\]
可用上述一致可积性，因为实指数不超过一。以 \(w=Y/m\)，
\(H_r(mw,m)e^{-mw^2/4}=(-2i)^r\partial_w^r e^{-mw^2/4}\)。
Plancherel 将未加相位的极限识别为 \(N(0,m/4)\) 乘其变量的 \(2r\) 次幂再归一。相位平移 \(-sm\)。这个极限没有零原子。[两频投影](EVEN.md) 在 \(|\omega|>T^{1/4}\) 上与负频投影相差至多 \(e^{-\pi T^{1/4}}\)，余下中心带质量趋零。故可见比例不超过负半线质量，即 (6) 第一式。未调制单点 r=0 在 \(m>0\) 同样给 \(\Phi(2s\sqrt m)\)，在 \(m=0\) 必须改用 [EVEN (4)](EVEN.md) 的单点检验。

## 4　无质量时必须保住缩小的分母

仅从第 3 节的两个零极限不能除出比例。记 \(w=TE,\ z=Tp,\ I_j=\int w^j e^{-w}d\mu\)。由应力正壳的能量密度除以 E 不减，\(I_1\ge2I_0\)。例如将 \(E e^{-TE}\) 归一，对递增权用同向协方差。横向角幂的额外下端无需使用。

令 \(M_r=\|\partial_u^r f_T\|^2\)。对快度自相关 \(D(T\cosh(t/2))\) 在零点作 \(2r\) 阶微分，
\[
 M_r=\int e^{-w}P_r(w)d\mu,\quad
 P_r(w)=(-1)^r(2r)![t^{2r}]\exp(-w(\cosh(t/2)-1)).
\]
首项是 \((2r-1)!!(w/4)^r\)。故 \(M_r\ge c_r I_r-C_r I_0\)，且频率矩 Jensen 给 \(M_r/I_0\ge(I_1/(4I_0))^r\ge2^{-r}\)。两式合并，\(I_r+I_0\le C'_r M_r\)。由实 \(|\sinh v|\ge |v|\)，
\[
                  \|B_T\|^2\ge(4/T)^r M_r.                          \tag{8}
\]

另一方面，未缩放角导数每项由 i 个偶阶对数导和 j 个奇阶对数导组成，\(2i+j\le r\)。在 \(|\alpha|\le 2rh/T\) 内它们绝对值分别至多 \(Cw\) 与 \(C(|z|+w/T)\)。令 \(c_T=\cos(2rh/T)\ge1/2\)。差商积分式及平方三角界给
\[
 \int z^2|B_T|^2d\mu
 \le C T^{-r}\int(1+w)^{r+1} e^{-(1-C'/T^2)w}d\mu.                 \tag{9}
\]
详细地，平方时分成 \(w^{2i}|z|^{2j+2}\) 和 \(w^{2i+2j}z^2/T^{2j}\) 两类，权为 \(e^{-c_Tw}\)。对 \(I_{l,k}(c)=\int z^{2l}w^k e^{-cw}d\mu\)，快度分部积分给
\(c I_{l,k}=(2l-1) I_{l-1,k+1}+k I_{l,k-1}\)，l≥1，k=0 时省第二项。归纳得其至多为常数乘 \(\int(1+w)^{l+k}e^{-cw}d\mu\)。第一类最高幂 \(2i+j+1\le r+1\)，第二类多出的至多 j 幂带 \(T^{-2j}\)，用 \(x^j\le j!e^x,\ x=w/T^2\) 吸收。\(1-c_T=O(T^{-2})\) 完成 (9)。

\(m=0\) 时由 (8)–(9)，
\[
 \frac{\|(e^{-is\sqrt T p}-1)B_T\|^2}{\|B_T\|^2}
 \le \frac{C s^2}{T}
 \frac{\int(1+w)^{r+1}e^{-(1-C'/T^2)w}d\mu}{I_0+I_r}\longrightarrow0.
\]
具体地，在 \(E\le\epsilon\) 时剩余因子至多 \(C(1/T+\epsilon)e^{C'\epsilon/T}\)，在 \(E>\epsilon\) 时用固定缓冲给指数尾，分母以 \(0<E<\epsilon/4\) 的正质量下控。故平移后的波在自身分母下仍与未平移奇波重合，旧域上端 \(1/2\) 成立。这一步没有假设阈值幂律、单粒子极点或固定 T 的下界能直接外推。

## 5　校准和可用的原场目标

若只想用 D 的尺度，另可在无常值的源上用放大后的 \(B_T\) 作为目标，要求 (5) 的有符号得分下端为 \(\gamma D(T)\)。这对 \(m=0\) 不可能，且至少给 \(m^r\ge\gamma/(2r-1)!!\)，在未平移旧域由奇性还可乘二。D 与 \(D_r\) 各有自己的真实反射配对。对任意有限 T，两者可以相差很多。若使用原八阶单源，(4) 的严格超额先排除 m=0，正质量分支再给 \(\Delta_\xi\ge(\Phi^{-1}(p_*))^2/(8s^2)\)。这些条件检验所需的 Wilson 正得分都还没有取得。
