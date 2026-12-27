# WD130　两邻片的条件方差与四维原作用的交换子

保留 [FI129](../physical-field129/README.md) 的基本表示 \(SU(2)\) 各向同性 Wilson 格、四元数半迹、三根虚单位的度量和乘积概率 Haar。空间、时间各周期至少四格。用全 Gauss 转移，所有中心电通量、平移标记、整数重数及首根的一份均在账内。下文的谱比较只用有限格。若用于物理表，沿原历史固定全部物理前缀，先在每个外盒内加细，再扩外盒，保留同一四维无限压强减法、同表实长度与相接口。最后才放大物理长度。记普通时间圆有 \(k\) 格，\(k a_{\rm tab}\to t>0\)，\(\beta\sim c_G\log(1/a_{\rm tab})\)。沿用 FI129 在固定物理前缀上正时长原热迹有界的输入。

**四条结论。**

* 对普通圆上的一整张原空间片，给定圆上其余每根原边，重抽这张片。WD11 给这项真实条件方差的整谱上端。由两邻片预测全体低态的公共标签，主项系数为一。无需在时间缝内选桥位置。WD24 还给每格独立计算的首函数版，逐根比较到 \(\tanh e_i\)。
* WD21 把条件方差从下方接到同一张普通片的跨边项。对角 Hessian 由逐边微分 Gauss 约束控制，费用只含一阶 \(\beta\)。WD36 另给纯四维的局部条件。在一批由时间平均的片函数作源的 Poisson 方程上，原低能窗要求作用量的曲率项抵消正项，**相对误差为 \(O(\beta/k^2)\)**。这里的作用量 Hessian 只用同一原方格上的四边，保留有向李括号。
* WD41–WD46 给完整热和、[S1](../physical-spectra116/RECORDS.md) 与纵长盒 32 的单尺度充分条件。S1 的版本容许热秩增长，可用真实重抽的圆周积分实现。
* WD51–WD55 给负实部面和有向交换子的取舍条件。若交换子付费不足，平方梯度的归一化高次矩必须按指数增长。WD64–WD66 在保留极慢谱例外的前提下，给长连通大场块的相对误差。WD56–WD58 提供可用有限矩阵检验的下端。

尚未从原作用证明这些充分条件的红外数值，也未证明 \(X_n J_n=O(1)\)、\(b_n\to0\) 或四维隙。

## 1　原群上的条件量

一步转移为 FI1 的 \(T\)，已除以这张有限空间格的正首根。对 Gauss 空间记
\[
 T f_i=\rho_i f_i,\qquad \rho_0=1,\quad e_i=-\log\rho_i,\quad
 K_j=\operatorname{Tr}T^j,\qquad E_k=\sum_i e_i\rho_i^k.
 \tag{WD1}
\]
用实正交基作计算，复化后再按空间平移及电角色分解。所有算子都与这些对称对易。令 \(X_t\) 是时层 \(t\) 的原空间片，\(X=X_0\)，原圆上所有时间键保留。对片密度、共同标记和归一化算子记
\[
 \begin{split}
 G_j(x)&=\sqrt{T^j(x,x)},\qquad
 g=G_k/\sqrt{K_k},\qquad d\mu_0=g^2\,dx,\\
 v_j(x)&=(\rho_i^{j/2} f_i(x))_{i\ge0}/G_j(x),\qquad
 c_j(x,y)=\langle v_j(x),v_j(y)\rangle
         ={T^j(x,y)\over G_j(x)G_j(y)},\\
 O h&=g h,\qquad
 \sigma=O^{-1}(T^k/K_k)O,\qquad
 \mathfrak X=1/\operatorname{Tr}\sigma^2=K_k^2/K_{2k}.
 \end{split}                                                       \tag{WD2}
\]
\(O\) 从 \(L^2(\mu_0)\) 到片 Haar 空间等距满射，取 Gauss 部分。每个 \(v_j\) 是单位向量，\(0<c_j\le1\)。\(\sigma\) 相对 \(\mu_0\) 的核正是 \(c_k\)。\(h_i=f_i/g\) 正交归一，但 \(h_0\) 一般不等于常数。比较全谱时始终连同第一个方向一起比较，再在根数中扣掉一份。

用 \(Z_e\) 记相邻的前后两根同号空间边，分别以实时间键搬到 \(X_e\) 的两端框架，再在 \(\mathbb R^4\) 中相加。给定 \(X\) 以外的全部原边，\(X\) 的条件律为
\[
 \pi_Z(dx)=c(Z)^{-1}\exp[-\beta V_Z(x)]\,dx,\qquad
 V_Z(x)=V(x)-\sum_e Z_e\cdot x_e,\quad
 V(x)=\sum_{p\ {\rm 磁面}}(1-\operatorname{Re}p).
 \tag{WD3}
\]
其中 \(|Z_e|\le2\)，\(c(Z)\) 是这张片的归一化积分。没有截断 \(Z\)。令
\[
 \begin{split}
 \langle h,R h\rangle &= \mathbb E\operatorname{Var}_{\pi_Z} h,\qquad
 \langle h,R_o h\rangle =
       \mathbb E\operatorname{Var}(h(X)\mid X_{-1},X_1),\\
 \langle h,D h\rangle &=\tfrac12\mathbb E|h(X_0)-h(X_1)|^2,\qquad
 P_j h=\mathbb E[h(X_j)\mid X_0],\quad D=I-P_1 .
 \end{split}                                                       \tag{WD4}
\]
\(R_o\) 只保留相邻空间片，时间键已积分，故 \(0\preceq R\preceq R_o\)。在 \(R_o\) 中，给两端 \(y,z\) 后中片密度为 \(T(y,x)T(x,z)/T^2(y,z)\)。\(I-R\) 是先取给定 \(Z\) 的条件期望再取其伴随的乘积，\(I-R_o\) 同理。它们及 \(P_1\) 都是正紧压缩。前两者由有界条件密度可见，后者由联合密度 \(T(x,y)T^{k-1}(x,y)/K_k\) 的正核展开可见。各亏损算子仅在常数上为零，因全部有限格密度严格正。以下用 \(r_j,r^o_j,d_j\) 分别表示 \(R,R_o,D\) 在所选标记集、去常数后的升序根，必要时以一补齐。此处 \(d_j\) 是片差分根，另用 \(d_n^{\rm th}\) 表示 S1 的热概率偏差。

给 \(Z\) 后独立抽两份 \(X,X'\)，有
\[
 \operatorname{Tr}\sigma R=1-\mathbb E\,c_k(X,X').
 \tag{WD5}
\]
\(R_o,D\) 分别换成其条件重抽或相邻实际片。若只知原 \(k\) 圆完整联合律，用真实相邻片的密度除以已知的未首根归一的一步正核，得 \(T^{k-1}\) 至一个常数，再乘一步并归一化迹即可恢复 \(T^k/K_k\)。因此 WD2、WD4、WD5 在不知首根绝对值时仍可计算。估计精度和样本量另计。没有用投影掉电扇区的迹或除以平移缝的迹。

## 2　两邻片同时预测，系数一

### 2.1　一个单位向量不等式

设 \(w,w'\) 独立同分布，都是实 Hilbert 单位向量，\(\mathbb E w=b v\)，\(\|v\|=1\)。设三者两两内积非负，记 \(x=v\cdot w,\ y=v\cdot w',\ z=w\cdot w'\)。则
\[
 \mathbb E\left[z\left|v-\frac{w+w'}{|w+w'|}\right|^2\right]\le1-b .
 \tag{WD6}
\]
用以下逐点式
\[
 2z\left(1-\frac{x+y}{\sqrt{2+2z}}\right)
 \le 1-\tfrac12(x+y)+\tfrac12(z-xy)
            \left({1\over1+x}+{1\over1+y}\right).
 \tag{WD7}
\]
给 \(w\) 或给 \(w'\) 以后 \(z-xy\) 的均值都为零，故 WD7 给 WD6。为证 WD7，写 \(x=\cos\theta,y=\cos\phi\)，角在 \([0,\pi/2]\)。由 Gram 正性，\(z\) 介于 \(\cos(\theta+\phi)\) 与 \(\cos(\theta-\phi)\) 之间。左端关于 \(z>-1\) 凸，右端仿射。在上端设 \(a=\cos((\theta+\phi)/2),\ d=\cos((\theta-\phi)/2)\)。左端等于 \(2(2d^2-1)(1-a)\)，右端等于 \(2d(1-a^2)/(a+d)\)。由 \(2d^2-1\le d\le d(1+a)/(a+d)\) 即得。下端互换 \(a,d\)。角的边界由连续性处理。

这一步有实际常数差别。取 \(w=bv\pm\sqrt{1-b^2}\,u\)，\(u\perp v\) 为单位向量，正负各半，\(1/\sqrt2<b<1\)。WD6 取等。若把预测器换成 \((w+w')/2\)，左端增加 \((2b^2-1)(1-b)^2/2>0\)。

### 2.2　用同一只原圆的全标签

暂记 \(G=G_{k-2}\)。在给定 \(x\) 的辅助计算中，取两份独立的
\[
 \nu_x(dy)={T(x,y)G(y)\,dy\over TG(x)},\qquad
 \mathbb E_{\nu_x} v_{k-2}(y)={G_k(x)\over TG(x)}v_k(x).
 \tag{WD8}
\]
实际 \(x=X_0,y=X_{-1},z=X_1\) 的联合律乘 \(K_k\) 后为
\[
   (TG(x))^2\,dx\,\nu_x(dy)\nu_x(dz)\ c_{k-2}(y,z).
\]
上式直接由 \(T^{k-2}(y,z)\) 的展开得到。实际两端的相关因子 \(c_{k-2}\) 正好是 WD6 中的 \(z\) 权。用 \(v_{k-2}(y)+v_{k-2}(z)\) 的单位化预测 \(v_k(x)\)，得到
\[
 K_k\operatorname{Tr}\sigma R_o
 \le \int TG\,(TG-G_k)
 \le \langle TG,G-G_k\rangle .
 \tag{WD9}
\]
第一步用了平方损失下条件均值的最优性。第二步用 \(T^2\preceq T\)。令
\[
 A=K_{k-2}-K_{k-1},\quad B=K_{k-2}-2K_{k-1}+K_k,\qquad
 \Delta_k=A+\sqrt{AB}.
 \tag{WD10}
\]
有 \(\langle G,G-G_k\rangle\le A\)，由两个向量的长度积至少为内积可见。同理 \(\|G-G_k\|^2\le B\)。
又 \(\|(I-T)G\|^2\le\langle G,(I-T)G\rangle\le A\)，末步来自 \(c_{k-2}\le1\)。所以
\[
 \boxed{\quad K_k\operatorname{Tr}\sigma R
       \le K_k\operatorname{Tr}\sigma R_o\le\Delta_k,\qquad
       K_k\operatorname{Tr}\sigma D\le\Delta_k .\quad}
 \tag{WD11}
\]

为核对最后一项，单位化前从 \(v_{k-1}\) 到 \(v_k\) 只需按根乘 \(\sqrt{\rho_i}\)。由两向量平方距离分解
\[
 1-c_k(x,y)\le L(x,y)(1-c_{k-1}(x,y)),\quad
 L={G_{k-1}(x)G_{k-1}(y)\over G_k(x)G_k(y)}\ge1 .
\]
按相邻实际片律，
\[
 \begin{split}
 K_k\mathbb E(1-c_{k-1}) &\le
      \langle G_{k-1},TG_{k-1}\rangle-K_k\le K_{k-1}-K_k,\\
 K_k\mathbb E (L-1)^2 &\le
   \int G_k^2\left(G_{k-1}^2/G_k^2-1\right)^2 \le B .
 \end{split}
\]
第一式用相邻密度的 \(T^{k-1}(x,y)\le G_{k-1}(x)G_{k-1}(y)\)。第二式先用算术平均代替几何平均，再按点以 \(\rho_i^k|f_i|^2/G_k^2\) 作 Jensen。用 \(0\le1-c\le1\) 及 Cauchy 即得 WD11。

固定物理前缀上逐根分出半个热时，有
\[
 A=E_k+O(K_{\lfloor k/2\rfloor}/k^2),\qquad
 B=O(K_{\lfloor k/2\rfloor}/k^2),\quad
 k\Delta_k=kE_k+O(K_{\lfloor k/2\rfloor}/\sqrt k).
 \tag{WD12}
\]
例如 \(A\) 的误差只需估 \(e^{-ku}|e^{2u}-e^u-u|\le C k^{-2}e^{-ku/2}\) 对 \(u\ge0,\ k\ge8\)。故对整个低能窗的任一单位线性组合
\[
    h\in {\cal B}_b=\operatorname{span}\{f_i/g: ke_i\le b\},
 \qquad\max\{\langle h,R_oh\rangle,\langle h,Dh\rangle\}
                        \le e^b\Delta_k=O_b(1/k).
 \tag{WD13}
\]
用的是正型的迹，未乘窗秩或边数。还可把相邻距离一格改为 \(l\) 格，同时把 \(R_o\) 改成给定 \(X_{-l},X_l\) 的条件方差。WD8–WD11 中的 \(T\) 换成 \(T^l\)，\(k-1,k-2\) 换成 \(k-l,k-2l\)，要求 \(2l<k\)。若 \(l=o(k)\)，右端为 \(lE_k+O((l/k)^{3/2}K_{\lfloor k/2\rfloor})\)。此扩展不将 WD3 的单格磁条件律套给宽带。

## 3　由原条件对数密度到跨边项

### 3.1　方差的对偶下端

以下去常数。用乘积三球的梯度和协变 Hessian。记 \(L=-\mu_0^{-1}\operatorname{div}(\mu_0\nabla)\)，\(L_Z\) 对 \(\pi_Z\) 同样定义。令
\[
 \begin{split}
 S_Z&=\nabla\log\pi_Z,\qquad
 \Gamma(x)=\operatorname{Cov}(S_Z(x)\mid X=x),\\
 b_e&=\nabla_e u,\qquad {\cal B}(u)=\int |b|^2\,d\mu_0,\\
 H(u)&=\mathbb E|L_Z u(X)|^2,\qquad
 C(u)=\mathbb E\langle b,\Gamma b\rangle .
 \end{split}                                                       \tag{WD14}
\]
条件分布取普通原圆。已知 \(X\) 后 \(S_Z\) 的随机部分只有 \(\beta\) 乘各 \(Z_e\) 的球切投影。于是
\[
 H(u)-C(u)=\|Lu\|^2,\qquad
 |\langle h,Lu\rangle|^2\le \langle h,Rh\rangle H(u).
 \tag{WD15}
\]
确实 \(\mathbb E[L_Zu\mid X]=Lu\)，且 \(\int L_Zu\,d\pi_Z=0\)。把 \(h\) 换成 \(h-\int h\,d\pi_Z\) 后用 Cauchy 即得。特别对真实的共同标签 \(h\in{\cal B}_b\cap1^\perp\)，取 \(u=L^{-1}h\) 得
\[
             \|Lu\|^2\le e^b\Delta_k H(u).
 \tag{WD16}
\]
这里保留了每个线性组合的同一个 Poisson 映射。

### 3.2　微分 Gauss 约束

定义
\[
 \begin{split}
 A_e&=-\mu_0^{-1}\operatorname{div}_e(\mu_0\nabla_e),\qquad
 N(u)=\sum_{e\ne h}\|\nabla_e\nabla_h u\|^2,\\
 H_\times(u)&=\sum_e\|A_eu\|^2+N(u),\\
 C_\times(u)&=\sum_{e\ne h}\operatorname{Re}
    \mathbb E\,\langle b_e,(\Gamma_{eh}-\beta\nabla_e\nabla_h V)b_h\rangle .
 \end{split}
 \tag{WD17}
\]
下标按块的输入、输出配对。对不同边分部两次给 \(\|Lu\|^2=H_\times-C_\times\)。混合块中，原电面条件势对两条不同空间边的混合导数为零。对 WD3 的混合密度微分才给 \(\Gamma_{eh}\)。同磁面的确定性 Hessian 要保留。

在任一顶点度为 \(m\) 的简单周期格上，对规不变 \(u\) 有
\[
 \boxed{\ \sum_e\big(\|\nabla^2_{ee}u\|^2+2\|b_e\|^2\big)
       \le {m-1\over2}\sum_e\sum_{h\sim e}\|\nabla_e\nabla_h u\|^2 .\ }
 \tag{WD18}
\]
其中 \(h\sim e\) 只收共顶点的其他边。证明时在边 \(e\) 起点用 \(X_a(x_e)=a x_e\)，终点用 \(Y_a(x_e)=-x_e a\)，\(a\) 遍历三根虚单位。以起点为例，\(X_{e,a}u\) 等于其余 \(m-1\) 条入、出边相应生成元之和的负值。用 \(X_{e,c}\) 再微分。右边每个生成元都与 \(x_e\) 无关，故平方和至多为 \(m-1\) 倍这一端的混合导数平方和。

左边矩阵 \((X_{e,c}X_{e,a}u)_{ca}\) 的对称部分为协变 Hessian，反对称部分为 \([X_{e,c},X_{e,a}]u/2\)。向量场按作用于函数的次序取交换子，直接对坐标函数微分得
\[
 [X_c,X_a]=X_{[a,c]},\qquad [Y_c,Y_a]=Y_{[a,c]},\qquad [a,c]=ac-ca=2a\times c .
\]
因此反对称部分的平方和为 \(2|b_e|^2\)。在终点用 \(Y\) 得同一左端，两端平均后求和即得 WD18。没有按规变固定树或选择场的对数支。

对 WD3 的加权 Laplace 分部积分给
\[
 H(u)=\mathbb E\big[|\nabla^2 u|^2+2|b|^2+
                       \beta\,\nabla^2 V_Z(b,b)\big].
 \tag{WD19}
\]
这里的 2 是单位三球 Ricci 系数。此式也可先在各边用协变二阶分部，再加不同边的交叉项。沿四边的乘积测地线，每个面价二次导数的绝对值至多 \((\sum_{e\in p}|b_e|)^2\)，来自对四元数乘积逐项微分。每条空间边在四个磁面内，外场还贡献至多 \(2|b_e|^2\)。所以在 \(m=6\) 的空间片，
\[
 \begin{split}
 N(u)&\ge (4/5){\cal B}(u),\\
 H(u)&\le (7/2)N(u)+18\beta{\cal B}(u)
          \le C_\beta H_\times(u),\qquad C_\beta=(7+45\beta)/2 .
 \end{split}                                                       \tag{WD20}
\]
这避开对角后验协方差的 \(O(\beta^2)\) 逐点估计。费用只随 \(\beta\) 一次增长。

### 3.3　两个紧算子的根

分别用 \(H,H_\times\) 作平方范数，记 \(C,C_\times\) 对它们的正相对特征值为 \(\xi_j,\zeta_j\)，各自递减，不足补零。在同一标记集内，
\[
 \boxed{\qquad r^o_j\ \ge\ r_j\ \ge\ 1-\xi_j\
               \ge {1-\zeta_j\over C_\beta}.\qquad}
 \tag{WD21}
\]
在固定格去均值的规不变 \(H^2\) 上，\(H\) 控制 \(\|Lu\|^2\)，后者控制 \(H^2\) 范数。可在乘积群的 Laplace 基先证无漂移的结论，再由有界一阶漂移、紧空间上正密度的 Poincaré 不等式吸收。\(H_\times\) 由 WD18、WD20 同样控制 \(H^2\)。反向连续性由定义给出。\(C,C_\times\) 只含一阶导数，故是紧型。WD15 与 WD17 排除了相对根一。

令 \(J:u\mapsto Lu\) 从以 \(H\) 度量的空间到去均值的 \(L^2(\mu_0)\)。它有界可逆。WD15 给 \(R\succeq JJ^*\)，而 \(J^*J=I-C\)，这里 \(C\) 用它相对 \(H\) 的算子表示。极分解与极小极大式得中间不等式。最后一步对 \(\|Lu\|^2/H(u)\) 和 \(\|Lu\|^2/H_\times(u)\) 用 WD20 与相同的极小极大式。也可直接对 WD16 的同一批 \(u\) 读
\[
 \qquad C_\times(u)\ge (1-C_\beta e^b\Delta_k)\,H_\times(u).
 \tag{WD22}
\]
可见对任一固定物理能窗，只靠单边的条件对数密度不足以提供全部抵消。现在跨边项中已知的磁面 Hessian 和真实邻片的后验交叉项可共同承担抵消。WD22 没有单独压低其中一个。

## 4　首函数版的逐根常数

本节单独在每个有限空间格的首函数 \(\psi=f_0\) 上作辅助计算。用平稳可逆转移 \(P=\psi^{-1}T\psi\) 的三片联合律，平稳密度 \(\psi^2\)。保留两处真实时间键，中心片给外部后的条件律仍是 WD3。对只读相邻空间片的版本，以
\[
    a=P(I+P^2)^{-1}h,\qquad  a(X_{-1})+a(X_1)
 \tag{WD23}
\]
预测 \(h(X_0)\)。预测器的平方范数为 \(2\langle a,(I+P^2)a\rangle\)，与目标的内积为 \(2\langle a,Ph\rangle\)。故
\[
 R^\infty\preceq R_o^\infty\preceq (I-P^2)(I+P^2)^{-1},
 \qquad
 e_j({\cal M})\ge \operatorname{artanh}r^{o,\infty}_j
          \ge \operatorname{artanh}r^\infty_j .
 \tag{WD24}
\]
这里从原根也去掉一份首根，适用所有标记，WD14–WD21 同样适用。完整热和由
\(1+\sum_j[(1-r^\infty_j)/(1+r^\infty_j)]^{k/2}\)
上控，\(k\ge2\) 时右边有限，因为 \(I-R^\infty\) 是条件期望核的 Hilbert–Schmidt 平方。这个辅助三片律由固定格的原一步确定。它不要求在物理表提取前先把原热圆送到无限长。下文其余各式回到普通 \(k\) 圆。

## 5　四维原作用上的局部判据

这里用 \(U\) 记全部四维原边，\(\mu\) 为 \(k\) 圆的 Wilson 概率。定义
\[
 {\cal L}=-\mu^{-1}\operatorname{div}(\mu\nabla),\qquad
 Wh={1\over k}\sum_{t=0}^{k-1}h(X_t).
 \tag{WD25}
\]
四维梯度包括所有时间边。只收规不变、时间平移标记为零的函数，并保留所需空间标记及空间中心角色。所测的具体方向取
\[
 {\cal U}=\{F={\cal L}^{-1}Wh:\ h\in L^2(\mu_0)\ {\rm Gauss},\
                       \int h\,d\mu_0=0\}
 \tag{WD26}
\]
并约定 \(F\) 均值为零。这项限制会排掉与整片时间平均正交的额外慢方向。以下两步保证用到整段平均时，范数与导数费用一起受控。

### 5.1　时间平均保留多少范数

对片上单位 \(h\)，记 \(d=\langle h,Dh\rangle\)，\(g_h=\|Wh\|^2\)。有
\[
 g_h={1\over k}\sum_{j=0}^{k-1}\langle h,P_jh\rangle
       \ge {1\over1+kd},\qquad g_h\ge1/k .
 \tag{WD27}
\]
确实 \(K_k\langle h,P_jh\rangle\) 是
\(\sum_{\alpha,\gamma}\rho_\alpha^{k-j}\rho_\gamma^j
 |\langle f_\gamma,h f_\alpha\rangle|^2\)。用实谱基，关于 \(j\) 是非负、凸、两端对称的序列。于是每项除以 \(K_k\) 后至少为
\([1-d\min(j,k-j)]_+\)。对这个折线函数用梯形和下控积分，平均至少为 \(1-kd/4\)（\(kd\le2\)）或 \(1/(kd)\)（\(kd\ge2\)），均足够。零项单独给 \(1/k\)。因此在固定格 \(W\) 的像闭，WD26 在 \(H^2\) 图范数也是闭空间。

### 5.2　只在证明中加一次独立高斯

写 \(V_{t,x}\) 为时间键。每个时间面 \(p=(t,e)\) 有 \(e=xy\)，用
\[
 X_p=X_{t,e},\quad Y_p=V_{t,x}X_{t+1,e}\bar V_{t,y},\quad
 H_p=\alpha X_p+\alpha^{-1}Y_p+\beta^{-1/2}N_p ,
 \qquad \alpha=13^{1/4}
 \tag{WD28}
\]
读取。\(N_p\) 独立标准四维正态。磁面不变。原时间面因子 \(e^{\beta X_p\cdot Y_p}\) 乘条件高斯后，交叉项逐面消去，只留下常数、
\(e^{-\beta|H_p|^2/2}\) 和
\(e^{\beta H_p\cdot(\alpha X_p+\alpha^{-1}Y_p)}\)。
因此给定所有 \(H\) 后，各组 \((X_t,(V_{t-1,x})_x)\) 独立。所有入时间键和同一时层的空间边仍在组内共同积分。令 \(A_0 J=\mathbb E[J(U)\mid H]\)，\(Q=A_0^*A_0\)。这些核按左端时层的顶点规变等变。空间的中心变换同时翻两份 \(X_p,Y_p\) 时也只翻相应的 \(H_p\)。标记、Gauss 性及时间平均都保留。由条件独立和相邻片差的全方差，
\[
 \begin{split}
 \langle Wh,(I-Q)Wh\rangle&=
      k^{-1}\mathbb E\operatorname{Var}(h(X_0)\mid H)\le d/k,\\
 \langle Wh,QWh\rangle&\ge g_h-d/k .
 \end{split}                                                       \tag{WD29}
\]
这一步的 \(1/k\) 来自给定辅助变量后同时独立的 \(k\) 组，未对原热圆假设独立。

写 \(m(U)=(\alpha X_p+\alpha^{-1}Y_p)_p\)。其微分在全部边梯度的直和范数中满足
\[
 \|Dm\|^2\le(\alpha+\alpha^{-1})^2+12\alpha^{-2}
        =c_4=2+2\sqrt{13}.
\]
空间边出现在前后两层，各对应一个等距搬运。每个面有两根时间边，每根时间边出现六次，故时间部分的平方上端为 \(12\alpha^{-2}\)。由高斯位置参数的得分，给定 \(U\) 后，
\[
 |\nabla QJ(U)|^2\le c_4\beta\,
           \operatorname{Var}(A_0J(H)\mid U).
\]
先取任一单位方向与中心化读数作 Cauchy，再取方向上确界即可，无维数因子。复值函数分实、虚两份。右端积分为 \(c_4\beta\langle J,(Q-Q^2)J\rangle\)，而 \(Q-Q^2\preceq I-Q\)。于是
\[
 \boxed{\qquad
      \|\nabla QWh\|^2\le c_4\beta\,d/k .
 \qquad}                                                         \tag{WD30}
\]
给定 WD13 的窗，WD27、WD29 同时给 \(QWh\) 一个正的范数下端。WD30 已经是全四维场上的 \(O_b(\beta/k^2)\) 平方梯度。高斯随即可以消去。对 \(F={\cal L}^{-1}Wh\)，
\(\langle Wh,QWh\rangle=\langle\nabla F,\nabla QWh\rangle\)。置 \(r=kd,\ q=r(1+r)\)。若 \(2q<k^2\)，由 WD27–WD30 得
\[
 { \|{\cal L}F\|^2\over \|\nabla F\|^2}
 \le {c_4\beta\, d\over k g_h(1-d/(k g_h))^2}
 \le {c_4\beta\,q\over k^2-2q}.
 \tag{WD31}
\]
故实际要检查的源和算子全是原场的量。低窗内并未逐根另选平滑器。

### 5.3　四边上的有向交换子

对实 \(F\)，用左乘生成的右不变标架 \(X_a(U_e)=aU_e\)，把梯度写成 \(\nabla_e F=b_e U_e\)。沿每个面选定一次正向，写 \(P_p=W_1W_2W_3W_4\)。正向边 \(W_i=U_e\) 取 \(a_i=b_e\)。反向边由 \((e^{s b_e}U_e)^{-1}=e^{-s\operatorname{Ad}_{U_e^{-1}}b_e}U_e^{-1}\) 得 \(a_i=-\operatorname{Ad}_{U_e^{-1}}b_e\)。搬到面首顶点后令
\[
 b_i^p=\operatorname{Ad}_{W_1\cdots W_{i-1}}a_i,\quad
 C_p=\sum_i b_i^p,\quad J_p=\sum_{i<j}[b_i^p,b_j^p].
\]
在乘积测地线上 \(P_p(s)=(\prod_i e^{s b_i^p})P_p\)。因而
\[
 P_p''(0)=(-|C_p|^2+J_p)P_p,\qquad
 (1-\operatorname{Re}P_p)''(0)
    =\operatorname{Re}P_p\,|C_p|^2+\operatorname{Im}P_p\cdot J_p .
 \tag{WD32}
\]
下列型的复化取实、虚两份之和。固定同一面首顶点规则，例如每个正向坐标方格都取它的起点。分别定义
\[
 \begin{split}
 H_4(F)&=\mathbb E_\mu[|\nabla^2 F|^2+2|b|^2+
                         \beta\sum_p |C_p|^2],\\
 C_4(F)&=\beta\,\mathbb E_\mu\sum_p
    [(1-\operatorname{Re}P_p)|C_p|^2-\operatorname{Im}P_p\cdot J_p].
 \end{split}                                                       \tag{WD33}
\]
与 WD19 相同的分部和 WD18 的 \(m=8\) 版给
\[
 \|{\cal L}F\|^2=H_4(F)-C_4(F),\qquad
 H_4(F)\ge c_W\|\nabla F\|^2,\quad c_W=2+4/7.
 \tag{WD34}
\]
这里 \(J_p\) 的次序不可打乱。\(H_4,C_4\) 的分开数值可随面首点规则变化，差不变。若要求额外旋转对称，可对面首点规则和面方向同时平均。

在 WD26 的同一标记子空间，以 \(H_4\) 为平方范数，记 \(C_4\) 的正相对根为 \(\eta_1\ge\eta_2\ge\cdots\)，不足补零。闭空间、固定格 \(H^2\) 到 \(H^1\) 的紧嵌入及 WD34 保证紧性与 \(\eta_j<1\)。置
\[
 u_j=c_W(1-\eta_j),\qquad
 \ell_j={\sqrt{1+4k^2 u_j/(c_4\beta+2u_j)}-1\over2}.
\]
则
\[
 \boxed{\qquad k d_j\ge\ell_j .\qquad}                             \tag{WD35}
\]
取 \(D\) 的前 \(j\) 根映入 WD26，在其中令 \(F\) 对 \(C_4\) 的前 \(j-1\) 个正方向按 \(H_4\) 正交。WD34 给
\(\|{\cal L}F\|^2/\|\nabla F\|^2\ge u_j\)。
若 \(q_j=kd_j(1+kd_j)<k^2/2\)，WD31 给 \(q_j\ge k^2u_j/(c_4\beta+2u_j)\)。否则这条已成立。反解即 WD35。

特别在原根 \(ke_i\le b\) 的同一窗内，取任一 \(h\in{\cal B}_b\cap1^\perp\) 和它在 WD26 的像。由 WD13 和 WD31，
\[
 \boxed{\quad C_4(F)\ge (1-O_b(\beta/k^2))H_4(F).\quad}             \tag{WD36}
\]
WD22 和 WD36 的相对根作用在不同空间，不能互换。若窗内有 \(m\) 根且包含首根，这给至少 \(m-1\) 维的共同子空间，不含常数标记时给 \(m\) 维。给前缀后也能读显式常数。在 WD31 用 \(d\le e^b\Delta_k\) 代入右端，再除 \(c_W\) 即为 WD36 的损失上端。只要某一所需维数满足 \(k^2(1-\eta_j)/\beta\to\infty\)，该维数就不能由有界物理能量支撑。反向不成立。WD36 约束的是整片源产生的梯度和原场曲率的联合律。普通圆上单个 \(\mathbb E(1-\operatorname{Re}P)=O(1/\beta)\) 不能对带 \(|C_p|^2\) 权的量或有向括号给出所需余量。

## 6　原圆上的热和与尾部条件

### 6.1　选择一套固定的读数

下表在全标记去常数后给每个方向的指数 \(s_j\) 和保留规则。最后一列为付费的算子 \(B_0\)，它的升序根乘 \(k\) 均不小于对应 \(s_j\)。最后一行以 WD35 为据。
\[
 \begin{array}{c|c|c|c}
  &s_j&\text{保留}&B_0\\ \hline
 {\rm WD4}&k r^o_j&r^o_j<1/2&R_o\\
 {\rm WD4}&k r_j&r_j<1/2&R\\
 {\rm WD21}&k(1-\xi_j)&\xi_j>1/2&R\\
 {\rm WD21}&k(1-\zeta_j)/C_\beta&\zeta_j>1/2&R\\
 {\rm WD35}&\ell_j&\eta_j>1/2&D
 \end{array}
 \tag{WD37}
\]
每行只留有限项。对固定 \(a>0\) 定义
\[
 Z_a=1+\sum_{\rm 保留}e^{-a s_j},\qquad
 \Theta=k\operatorname{Tr}\sigma B_0 .
 \tag{WD38}
\]
前两行还有不做谱截断的具体替换
\[
 Z_a=\operatorname{Tr}(I-B_0)^{\lceil a k\rceil}.
 \tag{WD39}
\]
例如 \(B_0=R\) 时，若 \(\nu\) 是实际 \(Z\) 的律，\(I-R\) 相对于 \(\mu_0\) 的核为
\[
  A_R(x,y)=\int {\pi_z(x)\pi_z(y)\over g(x)^2g(y)^2}\,\nu(dz).
\]
这里用相对 Haar 的 \(\pi_z\) 密度。对全片空间上写出的核取一端的顶点规平均，得到 Gauss 空间上用的核。平均保持非负。把所得核在 \(\lceil ak\rceil\) 个片变量上首尾相接逐项积分，就是 WD39。也可直接在规轨道空间使用相应推前密度。这样只用原圆上的条件分布、真实单片密度及 WD5 的同源核。有限多次重抽的积分精度尚无共同上端。

在固定物理前缀，令 \(p_i=\rho_i^k/K_k\)，\(H(p)=-\sum_i p_i\log p_i\)。则对以上各行和 WD39，
\[
 \boxed{\qquad
   \liminf_{\rm orig}\,[\log Z_a+a\Theta-H(p)]\ \ge0 ,
   \qquad \Theta\le k E_k/K_k+o(1).
 \qquad}                                                         \tag{WD40}
\]
第二式是 WD11、WD12。为证第一式，在 \(ke_i\le b\) 的全窗含首根取前 \(m\) 项。以零指数补常数。\(B_0\) 对 \(h_i=f_i/g\) 的对角元以递减权 \(p_i\) 求和，下控前 \(m\) 个升序根的同权和。对每个前缀用变分下端再分部求和即得。因此这 \(m\) 个根乘 \(k\) 均为 \(O_b(1)\)。WD37 的每行在未保留处的指数一致趋无穷，尤其最后一行至少为常数乘 \(k/\sqrt\beta\)。所以这些前 \(m\) 项都保留。WD39 中在这批方向上
\(-\lceil ak\rceil\log(1-r_j)=ak r_j+o_b(1)\)，另一行同理。

用窗内归一化的 \(p_i\) 作对数 Jensen，付费至多 \(a\Theta\) 除以窗内总概率。窗外概率及窗外熵在固定物理盒上均至多 \(C e^{-b/4}K_{\lfloor k/2\rfloor}\)，逐项分出半个热时即可。先过原限序，后令 \(b\to\infty\)。这个证明没有把无限多份补零根的指数相加，也没有对整体热迹的根顺序作交换假设。

因 \(H(p)=\log K_k+k E_k/K_k\)，对 \(0<a\le1\)，有
\[
              K_{\rm phys}(t)\le\liminf_{\rm orig} Z_a.           \tag{WD41}
\]
在 \(t=u_n,\ {\rm 空间}=u_n(4,8,32)\)，\(u_n=2^nu_0\) 的同一张表上，若此上端全尾有界即给 S1。下一个判据还容许秩增长。

### 6.2　只对超过热秩的部分收费

在每个固定盒上取
\[
 {\cal D}_n(a)=
  \liminf_{\rm orig}\mathfrak X
             [\log(Z_a/\mathfrak X)+a\Theta] .
 \tag{WD42}
\]
这里的 \(a>0\) 只需逐个固定物理盒先定，可在原限序后取以上读数和 \(a\) 的下确界。对任何一套，令原表 \(X_n=K_n(1)^2/K_n(2)\)，\(z_i=X_np_i-1,\ d_n^{\rm th}=X_n/K_n(1)-1\)，此处 \(p_i\) 已取物理表值。由 WD40，
\[
 \begin{split}
 {\cal D}_n(a)&\ge X_n[H(p)-\log X_n]
             =X_n\sum_i p_i[z_i-\log(1+z_i)]\ge0,\\
 \tfrac12(d_n^{\rm th})^2 &\le {\cal D}_n(a),\qquad
 X_n\sum_i p_i z_i^2\le 2(1+d_n^{\rm th})\,{\cal D}_n(a).
 \end{split}                                                       \tag{WD43}
\]
极限熵由上述半热时尾界得到。第二行用 \(v-\log(1+v)\ge v^2/(2\max(1,1+v))\) 对 \(v>-1\)，并在第一项保留一份首根的概率 \((1+d_n^{\rm th})/X_n\)。计算 WD42 可以用较松的 \(Z_a-\mathfrak X+a\mathfrak X\Theta\) 代替方括号乘积。

因此，若这些读数在同一原表上满足
\[
 \begin{array}{ll}
 \sup_n{\cal D}_n(a)<\infty
      &\Longrightarrow\quad X_nJ_n=O(1),\\
 {\cal D}_n(a)\longrightarrow0
      &\Longrightarrow\quad X_nJ_n=O(1),\quad
          \log(K_n(1)/K_n(2))\to0 .
 \end{array}                                                       \tag{WD44}
\]
第一行沿用 [S1 的两向比较](../physical-spectra116/RECORDS.md)，\(J_n=\log(\sqrt{K_n(1)K_n(32)}/K_n(33/2))\)。第二行再用 FI29 及其所列 #115 L1、L8 的全部原表输入，才推出立方首指数 \(b_n\to0\) 和严格初值。若只知第一行，且没有严格初值，则 [S2、S4](../physical-spectra116/RECORDS.md) 另要求，对每个固定 \(r>0\)，
\[
 \liminf_N {1\over\log N}\sum_{n<N}
               {{\cal D}_n(a)^{r/2}\over X_n}>0,\qquad
 \liminf_n X_n{\cal D}_n(a)>0 .
 \tag{WD45}
\]
第一项用 S2 中只收一份首根的版本和 \(p_0=(1+d_n^{\rm th})/X_n\)。第二项用 S4。WD42 保留 \(Z_a\) 与热秩之间的差，也保留全体方向的真实条件方差。只查一条量测或只查固定根数的局部边，不能得到这个上端。

### 6.3　同表的非零标记与单尺度 32

重算 WD37 中一行在指定非零空间标记集 \({\cal M}\) 内的第一指数 \(s_1({\cal M})\)，不作保留截断。取对应 \(B_0\)。按标记投影记
\[
 \boxed{\quad
 \sum_{i\in{\cal M}} e^{-t E_i^{\rm phys}}
 \le {\cal W}_{\cal M}(t)
 =\liminf_{\rm 同表}\liminf_{\rm orig}
   {\mathfrak X\,k\,\operatorname{Tr}(\Pi_{\cal M}\sigma B_0)
      \over s_1({\cal M})} .\quad}
 \tag{WD46}
\]
有限格根的下端已给
\(\operatorname{Tr}\Pi_{\cal M} T^k\le K_k k\operatorname{Tr}(\Pi_{\cal M}\sigma B_0)/s_1\)，且 \(K_k\le\mathfrak X\)。这里 \(\Pi_{\cal M}\) 在两侧用 \(O\) 识别。先保留任意有限批同表副本，过限再穷尽。若标记空间空则读零。没有用趋零的扭缝分母。固定格的首函数版也可直接取 WD24 的第一根，省掉 WD46 的分子。

具体沿 FI34–FI35 的 #114 同表标记分支，固定 \(Z>0,\ Y\ge7Z\)，\(\rho=100/121,\ a_*=2^{-256}(1-\rho)^{32}\)。在参考 \(Y/6,Y/6,Z\) 盒用全部非零三维标记、\(t=\rho Y/6\) 的 WD46 或 WD41 给 \(A(Y/6)\) 一个正有限上端 \(F_*\)。选 \(j+1>31\log(F_*/a_*)\)，\(j\) 非负整数，取固定有限 \(x\ge4\cdot6^jY\)。在 \(x,Y,Z\) 盒，\({\cal M}_x=\{m_x\ne0\}\)，任一条
\[
 {\cal W}_{{\cal M}_x}(t)\le e^{-32t/Y}
 \quad\text{或}\quad
 \liminf_{\rm 同表}\liminf_{\rm orig}
       {Y\operatorname{artanh}r^{o,\infty}_1({\cal M}_x)\over a_{\rm tab}}
      \ge32
 \tag{WD47}
\]
都给 \(Ye_*(x,Y,Z)\ge32\)。第二项的 \(r^{o,\infty}_1\) 还可换成 \(r^\infty_1\)、\(1-\xi^\infty_1\) 或 \((1-\zeta^\infty_1)/C_\beta\)。这三个下端均在 \({\cal M}_x\) 内按 WD24 的首函数三片律计算，WD14–WD21 中的片密度相应取 \(\psi^2\)。普通 \(k\) 圆的相对根只用于第一项。只有在 FI34 所列实表、首指数归零及其余接口都成立时才接到 FI35 的标记正隙。全零动量未受此结论约束。

## 7　有限表示和检验的边界

### 7.1　只截源

固定 \(P>3\)，\(q_s\) 为空间正边数，取
\[
 N=\lceil 4e\beta+\log_2(2q_s k^{P+2})\rceil,\qquad
 {\cal V}_N=\operatorname{span}\{1,\ F/g:\ F\in{\cal P}_{5N}\},
 \tag{WD48}
\]
其中 \(e\) 为自然对数的底，\({\cal P}_{5N}\) 每根边的四元数坐标次数至多 \(5N\)。先作 Gauss 和所需角色投影。对 WD37 可在此有限空间压缩 \(R_o,R,D\)。对 WD21 的相对根只测 \(u=L^{-1}h,\ h\in{\cal V}_N\cap1^\perp\)，对 WD35 只测 \(F={\cal L}^{-1}Wh\) 的同类方向。后两种仍要求解原加权 Poisson 方程。**不必**同时截方程的解。对第一、二行只需有限矩阵的积分。压缩亏损算子后取 WD39 时，在此空间作幂。

确实对 \(R\) 的对偶，WD15 对这些 \(u\) 的像恰好为 \({\cal V}_N\cap1^\perp\)，故 WD21 的极分解证明仍成立。WD35 的证明只用 \(D\) 的前若干方向，也逐字适用压缩。为核对覆盖率，在原窗写 \(f=T\tilde f\)，\(\|\tilde f\|\le e^{b/k}\|f\|\)。将输出片涉及的每份磁或电因子 \(e^{-t(1-z)}\) 暂换成 \(e^{-2t}\sum_{l=0}^N [t(1+z)]^l/l!\)，取实际 \(t=\beta/2\) 或 \(\beta\)。这是 FI77–FI80 的正余项估计，相对误差至多 \(2^{-N}\)。输出片每根边只触及四个磁面和一个电面，输出为 \(F_f\in{\cal P}_{5N}\)，误差核被 \(2q_s2^{-N}T\) 逐点支配。因而
\[
 \|h-F_f/g\|_{\mu_0}=\|f-F_f\|_{dx}
     \le e^{b/k}k^{-P-2}\|f\|,\qquad h=f/g .
 \tag{WD49}
\]
对固定 \(b\)，原窗秩至多 \(e^b K_k\)。线性近似后用 Gram 逆平方根正交化，矩阵元误差仍是 \(O_b(k^{-P-2})\)，因为 WD4 的算子均为压缩。WD40 的前 \(m\) 项变分证明及 WD41–WD45 不变。WD46 采用这种有限源时，在 \(k\operatorname{Tr}(\Pi_{\cal M}\sigma B_0)\) 上加 \(k^{-P}\) 再除。证明先留固定窗内任意有限批副本，以 WD49 支付该批压缩误差，最后才穷尽。因此未以高于真实根的任意有限维 Ritz 根冒充原根下端。此处 \(N=O(\beta)\)，总维数仍可能随空间体积指数增长。

### 7.2　反查

**圆群和三色 Maxwell。** \(U(1)\) 的左架微分无反对称交换子，WD18 的 \(2\|b\|^2\) 和 WD34 的相应正下端消失。两邻片方差的正转移推导仍适用。对 FI129 的一个自由横振子，格频率 \(\omega>0\)，普通 \(k\) 圆的单片方差与条件方差分别为
\[
 C={\coth(k\omega/2)\over2\beta\sinh\omega},\qquad
 C_{\rm cond}={1\over2\beta\cosh\omega},\qquad
 r=C_{\rm cond}/C=\tanh\omega\,\tanh(k\omega/2).
 \tag{WD50}
\]
给定两邻片的均值为 \((X_{-1}+X_1)/(2\cosh\omega)\)。原片与条件重抽片为相关系数 \(1-r\) 的联合正态，故第 \(m\) 个 Hermite 阶的亏损为 \(1-(1-r)^m\)。WD21 中 \(1-\xi\) 的对偶下端为 \(mr/(1+(m-1)r)\)，由 \(Lu=(m/C)u\)、\(\Gamma=C_{\rm cond}^{-1}-C^{-1}\) 得到。一次项取等。首函数三片的第一亏损为 \(\tanh\omega\)，WD24 逐根常数在第一根上不可增大。

三色只添振子重数。最低纯纵动量、旁观动量为零的横振子满足 \(\omega=2\operatorname{arsinh}(\sin(\pi/N_x))\)。先在 \(x=Y\) 加细给 \(YE\to2\pi\)。在每个有限 \(x,Y,Z\) 加细后固定 \(Y,Z\) 送 \(x\to\infty\)，给 \(YE=2\pi Y/x\to0\)。两者都达不到 32。真紧 \(U(1)\) 仅在已知有此 Maxwell 控制的非零频率通道作这项比较，零模、通量及相分支须另计。

**四维共形窗口。** 固定形状的非平凡尺度不变热表可有有限 \(X,J\) 和固定正 \(d^{\rm th}\)。此时 WD43 甚至强迫 \({\cal D}_n\) 有正下端。S1、局部共同紫外形状、相对抵消的必要性都没有给共形表加隙。

**固定 \(Z=Z_c\) 的三维 Ising 临界对照。** 若该临界表满足 #114 其余假设且 \(m_G(Z_c)=0\)，WD47 与参考热和、选取纵长及同表输入不能同时达到。先固定 \(Y,Z\) 拉长 \(x\)，再改变 \(Y\)，与三边同比例放大属于不同的极限。未从其中一序推出另一序的一致下端。

**限序。** WD1–WD11、WD14–WD35 的有限格恒等式和比较均在普通原群上。WD24 单独使用有限格首函数。WD12–WD13、WD36 的阶数和 WD40–WD49 中涉及物理结论的地方先对每个固定形状按原提取取限，再沿同一张表作物理尺度操作。WD28 的高斯只在证明中读一次，WD33 没有新作用或平滑参数。以上没有从有限测试模型推出原表上任一全尾数值。

## 8　把有向括号与负实部面分开

WD33 的曲率有两种可能的负贡献。可以在真实的共同方向上量化两者间的取舍。取 WD36 的任一非零 \(F\)，写 \(b_e=\nabla_e F,\ B_F=\|\nabla F\|^2,\ n_E=\#\{\text{四维正边}\}\)。对复值方向照旧分两份。定义
\[
 \begin{split}
 J(F)&=-{\beta\over B_F}\mathbb E_\mu
                       \sum_p\operatorname{Im}P_p\cdot J_p,\qquad
 B_\pm(F)={\beta\over B_F}\mathbb E_\mu
                       \sum_p(\pm\operatorname{Re}P_p)_+ |C_p|^2,\\
 M_l(F)&={n_E^{\,l-1}\over B_F^l}
                    \sum_e\mathbb E_\mu |b_e|^{2l},\qquad l>1.
 \end{split}                                                       \tag{WD51}
\]
\(M_l\) 是先均匀抽一根边、再按原圆取场后，平方梯度除以其均值的 \(l\) 次矩。WD31–WD34 直接给
\[
 J(F)+B_-(F)=2+{\|\nabla^2 F\|^2\over B_F}+B_+(F)
              -{\|{\cal L}F\|^2\over B_F}
    \ge {18\over7}+B_+(F)-O_b(\beta/k^2).
 \tag{WD52}
\]
取 FI129 §9.2 的单面指数矩输入，固定 \(0<\tau<1\)，记其上端为 \(C_\tau\)。只用 FI93 也可取足够小的固定正 \(\tau\)。对任一 \(0<\delta\le1\)，一根边邻接至少一个 \(1-\operatorname{Re}P_p\ge\delta\) 的面，其概率至多 \(6C_\tau e^{-\tau\beta\delta}\)。用 \(|C_p|^2\le4\sum_{e\in p}|b_e|^2\)，先分摊给边，再在上述联合律用 Hölder 得
\[
 {\beta\over B_F}\mathbb E\sum_{1-\operatorname{Re}P_p\ge\delta}|C_p|^2
   \le 24\beta\,(6C_\tau e^{-\tau\beta\delta})^{1-1/l}M_l(F)^{1/l}.
 \tag{WD53}
\]
故只要有一个固定 \(\varepsilon>0\) 满足 \(J(F)\le18/7-\varepsilon\)，沿此列对每个固定 \(l>1\) 均强迫
\[
             M_l(F)\ge c_{\varepsilon,l,\tau}\,
                       \beta^{-l}e^{\tau(l-1)\beta}.
 \tag{WD54}
\]
这由 \(\delta=1\) 的 WD53 控制 \(B_-\)。反之，若在某个固定 \(l>1\) 上 \(\log M_l=o(\beta)\)，则真实方向必须给 \(J(F)\ge18/7-o(1)\)。若还知 \(J(F)=O(1)\)，用 \(\delta=1/2\) 及 WD52 得
\[
 \mathbb E_\mu\sum_p |C_p|^2=O(B_F/\beta),\qquad
                         \|\nabla^2 F\|^2=O(B_F).
 \tag{WD55}
\]
因 \(1-\operatorname{Re}P_p<1/2\) 的部分可对 \(B_+\) 收费。由此同时排除了括号的有向相关消失、平方梯度在随机原边上的归一化高次矩仅作次指数增长的分支。WD54 针对原场和边上的联合集中，不能仅凭固定局部低态的压缩结论排除。若角度很小却有方向一致的括号，WD52 仍允许它付费。

## 9　无需精确求 Poisson 方程的有限下端

WD48 的源可再配两个机械可验的有限矩阵。第一个只用条件密度。第二个容许任意近似向量场，并保留可显式支付的散度余项。二者都按实际原格构造。下文固定 WD48 去常数后的正交基 \(h_i\)，相应比较中仍将常数指数零另补一份。

**片上。** 任取同数目的测试 \(u_i\in H^2\) 使
\(M_{ij}=\langle h_i,L u_j\rangle\) 可逆，例如取 \(u_i=h_i\)，此时 \(M\) 恰为梯度 Gram 矩阵。记 \(H_{ij}=\mathbb E\,\overline{L_Zu_i}L_Zu_j\)。WD15 对全部线性组合优化给
\[
                 R|_{{\cal V}_N\cap1^\perp}\succeq M H^{-1}M^* .
 \tag{WD56}
\]
左端为压缩。在 WD37 第二行可用此矩阵的根代 \(r_j\)，并按该根小于 \(1/2\) 截取。其指数下端也能放入 WD46 的有限源版。选 \(u_i=h_i\) 时只要普通单片密度的前两阶导数和 WD3，无未知 Poisson 解。

**全圆。** 对源 \(h=\sum_i c_i h_i\)，任选线性依赖 \(c\) 的光滑切向场 \(Y_h\)。以 \(\operatorname{div}_\mu Y=\mu^{-1}\operatorname{div}(\mu Y)\)，\(R_h=Wh+\operatorname{div}_\mu Y_h\)。取任一 \(\epsilon>0\)，定义两个正型的矩阵
\[
 c^*G c=\|Wh\|^2,\qquad
 c^*B c=(1+\epsilon)\|Y_h\|^2+
       (1+\epsilon^{-1})\,{e^{2\beta n_P}\over3}\|R_h\|^2,
 \qquad n_P=\#\{\text{全部原面}\}.
 \tag{WD57}
\]
因乘积概率 Haar 的第一根为 3，而相对密度的最大、最小值比至多 \(e^{2\beta n_P}\)，比较方差的最佳常数逼近和梯度积分给
\(\lambda_1^+({\cal L})\ge3e^{-2\beta n_P}\)。\(R_h\) 的均值为零。对 \(F={\cal L}^{-1}Wh\) 分部得
\[
 \|\nabla F\|^2=\langle \nabla F,Y_h\rangle+\langle F,R_h\rangle
 \quad\Longrightarrow\quad \|\nabla F\|^2\le c^*B c .
 \tag{WD58}
\]
因此将 \(G c=\nu B c\) 的升序根放到 WD35 中 \(u_j\) 的位置仍给 \(k d_j^N\ge\ell_j(\nu_j)\)。确实 WD35 只需 \( {\|{\cal L}F\|^2}/{\|\nabla F\|^2}\) 在任何 \(j\) 维源中有一向不低于 \(u_j\)，WD57–WD58 和极小极大式正给此事。在 WD37 最后一行改取 \(\ell_j(\nu_j)<k/4\)，付费仍取 \(D\)。这是全圆原散度的有限检验。WD57 的余项常数随四维体积指数增长，准确满足散度方程或另有较好的余项界才有实际优势。它不充当不随体积变坏的物理输入。

## 10　主项系数的自由振子反算

进一步在 WD50 的实振子上求整谱收缩。高斯转移卷积 \(k\) 次后，平方项由 WD2 的分母相消，得到
\[
 c_k(x,y)=\exp\left[-{\beta\sinh\omega\over2\sinh(k\omega)}
                              (x-y)^2\right],\qquad
 \operatorname{Tr}\sigma R=
       1-\left(1+{\tanh\omega\over\sinh(k\omega)}\right)^{-1/2}.
 \tag{WD59}
\]
第一式可将内部 \(k-1\) 点高斯积分消掉，用对角 \(2\cosh\omega\)、旁对角 \(-1\) 的三对角行列式 \(\sinh(k\omega)/\sinh\omega\)。第二式由条件重抽的差为方差 \(2C_{\rm cond}\) 的正态。又 \(E_k/K_k=\omega/(e^{k\omega}-1)\)。先固定 \(s=k\omega>0\) 连续化，
\[
 {K_k\operatorname{Tr}\sigma R\over E_k}\longrightarrow
          {1\over1+e^{-s}},\qquad
 Z_a^{\rm WD39}\longrightarrow
       {1\over1-\exp[-a s\tanh(s/2)]}.
 \tag{WD60}
\]
第二式由 WD50 的 Hermite 重抽根求和。再取 \(s\to\infty\) 时第一式趋一，故正转移下 WD11–WD12 的普适主项系数无法统一降低。这里没有声称在所有四维 \(SU(2)\) 片上都逼近等号。

## 11　对四维 Poisson 方向剔除大连通块的相对费用

FI94–FI95 的原臂插入上端不能直接用于 \(\nabla{\cal L}^{-1}Wh\)。这里把可能的极慢谱单列后，可在 WD52 的 \(B_F\) 归一化下删去一类面。以下指数 \(P>2\) 任意固定。设
\[
 \lambda_*=\beta k^{-P},\qquad
 {\cal A}_b={\cal B}_b\cap1^\perp,\qquad
 {\cal A}_b'=\ker\left(\mathbf1_{(0,\lambda_*)}({\cal L})W
                                      \big|_{{\cal A}_b}\right).
 \tag{WD61}
\]
在同一标记集工作。损失的维数恰为所示投影映射的秩，不超过该标记内四维生成元在 \((0,\lambda_*)\) 的根数。如果损失了全部方向，这一分支本身就要求至少 \(\dim{\cal A}_b\) 个如此慢的四维方向，并要求它们与共同时间平均有足够的秩。这里未给这个秩的原上端。

对任一单位 \(h\in{\cal A}_b'\)，仍取原来的 \(F={\cal L}^{-1}Wh\)，不用改 Poisson 方程。WD27、WD31 给 \(B_F\ge c_b k^2/\beta\)。逐点 Cauchy 及 WD2 给 \(\|h\|_\infty\le e^{b/2}\sqrt{K_k}=O_b(1)\)。四维可逆热流对 \(L^\infty\) 压缩，因常数保持且由最大值原理保正。又 \(\|e^{-s{\cal L}}Wh\|_2\le e^{-s\lambda_*}\)。按 \(L^2,L^\infty\) 插值再对 \(s\) 积分，得到
\[
 \|F\|_p\le C_{p,b}/\lambda_*\quad(2\le p<\infty),\qquad
 \|\nabla^2 F\|_2^2\le1+24\beta B_F .
 \tag{WD62}
\]
后式用 \(\|{\cal L}F\|\le1\) 与每根四维边进六个面，每面二次导数的下端为减去四倍四边切向量长度平方和。

固定 \(1<l<2\)，取 \(p=2l/(2-l)\)。对 \(\int|\nabla F|^{2l}\) 分部一次后以 \(p,l/(l-1),2\) 三项 Hölder 得
\[
 \left(\int |\nabla F|^{2l}\right)^{1/l}
 \le \|F\|_p\,[\|{\cal L}F\|_2+(2l-2)\|\nabla^2 F\|_2] .
\]
这里 \(\nabla|\nabla F|^{2l-2}\) 与 \(\nabla F\) 缩并后的绝对值至多 \((2l-2)|\nabla F|^{2l-2}|\nabla^2 F|\)。可先将平方长度加正数后送零。复值时将两实分量同时分部并用向量 Cauchy。因 \(n_E=O(k^4)\)，
\[
                 M_l(F)\le C_{b,l} k^{4(l-1)+l(P-1)} .
 \tag{WD63}
\]
这里只从谱排除和低能窗得到多项式上端。它还不足以排除 WD54。

固定有界度的原面邻接关系，例如共一边。取 \(\delta>0\)，令 \({\cal J}_{m,\delta}\) 是属于某个连通面集 \(S\) 的全部面，要求 \(|S|\ge m,\ \sum_{p\in S}(1-\operatorname{Re}P_p)\ge\delta |S|\)。由 FI93 的多面指数矩，取其中固定可用的 \(\gamma>0\)。对每根指定边，邻面遇到 \({\cal J}_{m,\delta}\) 的概率至多
\(C_m e^{-\gamma\beta\delta m}\)。确实含指定起面的 \(l'\) 面候选数至多 \(C^{l'}\)，由生成树往返遍历编码可见。乘 FI93 的 \(e^{-\gamma\beta\delta l'+O(l')}\) 后求几何和。因先均匀抽边，此处没有再乘四维体积。

选固定 \(m\) 使 \(\gamma c_G\delta m>2P+2\)。可取 \(l<2\) 充分接近二，使左边仍大于 \(4+(P-1)l/(l-1)\)。用 \(|J_p|\le3\sum_{e\in p}|b_e|^2\)、WD53 的同一 Hölder 和 WD63，得到
\[
 \boxed{\quad
 \sup_{0\ne h\in{\cal A}_b'}
 {\beta\over B_F}\mathbb E\sum_{p\in{\cal J}_{m,\delta}}
              (|C_p|^2+|J_p|)=o(1).
 \quad}                                                          \tag{WD64}
\]
空空间按零计。上端在常数倍内是
\(\beta k^{4(1-1/l)+P-1} e^{-\gamma\beta\delta m(1-1/l)}\)。
若要求 \(o(\beta/k^2)\) 而非 \(o(1)\)，把 \(2P+2\) 改为 \(2P+6\) 即可。取 \(\delta=1\) 便覆盖达到该大小的负实部连通块。故在保留的共同方向上，这类块单独不足以支付 WD52。孤立小块、平均面价很小的区域和 WD61 的秩损失仍待控制。删除只作用于 WD33 或 WD52 积分中的面项，原测度和 Poisson 解均不先截断。

### 11.1　只对有固定重叠的慢方向计数

若允许改用有限时间的 Poisson 积分，可以把 WD61 的秩条件换成**固定重叠下端**。取
\[
 \lambda_\circ={\beta\over k^2\log k},\qquad
 P_\circ=\mathbf1_{(0,\lambda_\circ)}({\cal L}),\qquad
 T_\circ={\log4\over\lambda_\circ}.
\]
在 \({\cal A}_b\) 上对二次型 \(\|P_\circ Wh\|^2\) 相对 \(\|Wh\|^2\) 求广义根。只去掉大于 \(1/4\) 的方向。这些方向张成的整个子空间都必须有超过四分之一的时间平均平方范数落在该极慢谱内。在余下的子空间统一改用
\[
                 F_\circ=\int_0^{T_\circ}e^{-s{\cal L}}Wh\,ds .
 \tag{WD65}
\]
此时 \(\|e^{-T_\circ{\cal L}}Wh\|\le(1/2+1/4)\sqrt{g_h}\)。WD29 和 \(\|QWh\|\le\sqrt{g_h}\) 给
\[
 \operatorname{Re}\langle {\cal L}F_\circ,QWh\rangle
             \ge g_h/4-d/k\ge g_h/8
\]
对单位 \(h\) 及充分细格成立。故 WD30 给 \(B_{F_\circ}\ge c_b k^2/\beta\)。同时 \(\|{\cal L}F_\circ\|\le1\)、\(\|F_\circ\|_\infty\le C_b T_\circ\)。对 WD62 后的分部直接取 \(l=2,p=\infty\)，得到
\[
 M_2(F_\circ)\le C_b k^6(\log k)^2,\qquad
 C_4(F_\circ)\ge (1-O_b(\beta/k^2))H_4(F_\circ).
 \tag{WD66}
\]
第二式由 WD34 及刚证的梯度下端可见。于是对 \(F_\circ\) 的同一批组合，WD52–WD55 仍成立。WD64 的两种精度分别只需
\(\gamma c_G\delta m>6\) 及 \(>10\)。这条只用 \({\cal L}\) 的正向热流和同一批片源。\(F_\circ\) 一般不在 WD26 中，不能直接拿去代替 WD35 的相对根空间。

## 12　确定性复核

在本目录运行 `python3 -I -B check.py`。主脚本通过 2,181 项断言后，以独立子进程运行 [bridge.py](bridge.py) 的补验。导入 `check.py` 不启动子进程。两份脚本只依赖标准库、NumPy 和 SciPy，导入数值库前设单线程，无随机数，不写缓存或外部数据。

* 在 Gram 允许的整条弦上核对 WD7。在非平移对称的正核和有完整 Fourier 标记的正核上，直接求三片联合律、两邻片重抽、热权迹、WD24 的算子差、时间平均、标记分母和熵上端。等权平台和两档热权另验 WD43。
* 对一个由四根空间边围成的真实 \(SU(2)\) Wilson 方格加时间，采用全 Gauss 闭环。以 \(x=\operatorname{Re}P\) 作径向变量，电卷积在角色 \(U_j(x)\) 上的权是 \([I_{j+1}(\beta)/I_1(\beta)]^4\)。保留 \(0\le j<38\)，用 46、64 点第二类 Chebyshev 求积互查。对电面插入用 Bessel 导数和独立 Haar 角积分。由闭圆核微分单片对数密度，核对 WD17、WD62 后的分部和 WD15 的 \(H-C\)。按 WD19 组装 \(H\) 时，势的 Hessian 项在 \(H-C\) 中抵消。此例的重抽已积分时间键，故 WD15、WD21、WD56 的对偶下端只与 \(R_o\) 比较。\(\beta=4,k=4\) 时 \(K_k=1.000002341\)，\(K_k\operatorname{Tr}(\sigma R_o)\simeq2.3341\,10^{-6}\)，WD11 上端约 \(0.0029187\)。六列上的 WD21 对偶最小根约 \(0.87497\)，相应两邻片条件方差最小根约 \(0.99693\)。
* 在确定的周期 \(4^4\) 非交换四元数配置上，逐面将 WD32 与两种步长的中心差分消主误差比较。最大绝对误差约 \(1.75\,10^{-9}\)。另验 WD28 高斯分解、读数 Jacobian、WD52 有向分拆和 WD53 的边计数。这里测的是逐点公式和确定性 Hölder，没有对四维热表作抽样推断。
* 以自由振子的循环精度矩阵核对两邻片回归、时间平均、条件独立、Poisson 源、WD58 的余项和 WD59 的高斯积分。另验 WD60、两种纵长次序、WD64–WD66 的谱投影算式及幂次。有限谱和振子只用作反算。WD44、WD47 的四维输入、排除 WD54 增长所需的高次矩上端和 WD61 或 WD65 的慢方向数均未由数值给出。

### 12.1　保留时间键的独立反查

运行 `python3 -I -B bridge.py` 也可单独复核。取 [FI129](../physical-field129/README.md) 的共轭规单环，空间只有一根群变量 \(X\)，\(x=\operatorname{Re}X\)，\(V(X)=1-x\)。这只检验 WD15、WD19、WD56 的条件积分和符号。单环不满足 WD18 的简单周期格前提，所得根不代入四维判据。

记 \(s_x=1-x^2\)，\(\operatorname{sinhc}(a)=\sinh(a)/a\)，零处取一。相对径向 Haar \((2/\pi)\sqrt{s_x}\,dx\)，将一根时间键的共轭转动平均后，一步核正比于
\[
 e^{\beta((x+y)/2+xy)}\operatorname{sinhc}(\beta\sqrt{s_xs_y}).
\]
两邻片的实部 \(y,z\) 按 \(T^2(y,z)T^{k-2}(y,z)/K_k\) 积分。用各自的时间键把邻片搬到中片，令 \(v\) 为两根搬运后虚部的夹角余弦。给 \(y,z\)，设
\[
 r=1+y+z,\quad q^2=s_y+s_z+2v\sqrt{s_ys_z},\qquad
 A=\beta q\sqrt{s_x}.
\]
两根时间键的 Haar 转动在加入电面权前独立，故 \(v\) 的底测度是 \(dv/2\)。积分中片虚部方向后，\((x,v)\) 的条件密度相对径向 Haar 和 \(dv/2\) 正比于 \(e^{\beta r x}\operatorname{sinhc}(A)\)。对径向函数，保留 \(v\) 就保留了条件外场的全部相关信息，给 \(y,z,v\) 求方差得到 \(R\)，先积分 \(v\) 再求方差得到 \(R_o\)。后者另用两步核的条件均值交叉核对。

令 \(w\) 为中片虚部与两根搬运后虚部之和的夹角余弦。给 \(x,y,z,v\)，其密度正比于 \(e^{Aw}\)，故 \(\mathbb E(Aw)=A\coth A-1\)，\(\mathbb E[(Aw)^2]=A^2-2\mathbb E(Aw)\)，在 \(A=0\) 处两矩均取零。由球面梯度得
\[
 L_Zu=-s_xu''+(3x-\beta r s_x+x A w)u',\qquad
 \beta\nabla^2 V_Z(\nabla u,\nabla u)=(\beta r x+A w)s_x|u'|^2 .
\]
第一式直接平方算 \(H\)，第二式独立代入 WD19。将条件得分的后验方差与闭圆密度的二阶导数比较，另验 \(H-C=\|Lu\|^2\)。

取 \(\beta=2,k=5\)，\(h_i=u_i\) 为 \(x,x^2,x^3\) 各自去均值，根均相对这三列的 Gram 矩阵计算。实部用第二类 Chebyshev，夹角余弦 \(v\) 用 Legendre，分别以 14、24、36 点互查。\(MH^{-1}M^*,R,R_o\) 的最小根依次约 \(0.83601816,0.91494466,0.91951771\)。直接求矩阵差，\(R-MH^{-1}M^*\) 和 \(R_o-R\) 的最小根约 \(0.045554,4.3571\times10^{-5}\)。本次 WD19 和 WD15 等式的最大矩阵元残差分别约 \(1.42\times10^{-14},6.22\times10^{-15}\)。
