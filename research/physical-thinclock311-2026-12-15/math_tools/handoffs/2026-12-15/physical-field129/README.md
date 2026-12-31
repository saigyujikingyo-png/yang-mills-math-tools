# 第 129 轮 FI　单缝平方预测、局部约化态和跨边协方差

本稿用基本表示 \(SU(2)\) 的四维各向同性 Wilson 作用。实部是半迹，单位四元数的欧氏范数为一。取三根虚单位为正交李基。每面价 \(1-\operatorname{Re}P\)。所有原表保留完整 Gauss 迹、全部中心电通量、真实平移、整数重数、同一历史及同一四体积减法。有限物理前缀先定好全部形状、读数与位移，按原提取在每个外盒内加细、再扩外盒，最后沿物理层取列。下文的一步始终是实际的原格步。只在**电核内部**作欧氏高斯插值或群热核分割。

**这次消掉的项。** [第 128 轮 B17–B23](../physical-probe128/README.md) 把能级响应写成跨缝磁力，并证明了固定模板的共同紫外首项。本稿走另一条路。原缝内热方程的两个端点恰好给回整份磁面导数。把转移 \(T\) 的首根归一为一后，有
\[
 \partial_\beta T=\text{同一张桥片上逐边平方预测误差的中心化插入}+R,
 \qquad
      -\frac{I-T^2}{2\beta}\preceq R\preceq\frac{I-T^2}{2\beta}.
\]
精确形式见 FI8、FI12。\(R\) 的每个热迹、热共振及整段幂导数费用都已经付清，无须乘一个未知的空间体积上端。真空参考下有此全谱不等式。只取一张普通圆的单片边缘也能用 FI16 控制热权压缩，允许相等和相碰的根。

* FI23–FI29 在普通圆上只用比一格还窄的一个切口。比较不同长度的圆时，可各取自身最优预测器，也可合并资料只训练一个。改知或不知来源标号，最小平方误差的**增益**乘回四体积后趋零。各来源在同一预测器下的**误差之差**仍须保留。等价的 Fisher 信息式见 FI24。
* FI32–FI36 把真实转移前 \(j\) 个能量的和从下方接到三维单片概率的一个加权 Laplace 算子。比较保留每一条平移标记，给有限纵长的单尺度 32 判据。FI37–FI46 再证明，每条轻模都迫使**不同边之间**的后验协方差在相应的梯度方向上付出正量。即使把所有单边条件律完全放开，仍有 \(4/5-o(1)\) 的非交换代价。仅靠彼此独立的单边误差无法实现这条逃逸路径。
* FI47–FI67 将谱比较移回一只普通圆。对群值读数，\(4/5\) 在每个切口位置都精确成立。能量有限迫使跨边协方差的相对特征值以 \(O(\beta/k)\) 的平均误差接近一。FI65、FI66 只需要接近完全抵消的部分。FI77–FI80 另给每边表示次数 \(O(\beta)\) 的有限矩阵检验。
* **FI68–FI76 是与单尺度判据独立的排除结果。** 在任何固定数目的原边上，所有范数至多一的局部算子压到整个低能窗都趋于标量。算子可随格距变化，也可量测回路变量的非对角相干性。FI69 给出树坐标下局部约化态的迹范数极限，FI81–FI84 算出它的全部占用权。固定次的电、磁权可用 FI75 控制余项。
* FI85–FI89 在一个可检验的例外集以外，给整块热共振使用原圆自身的预测器。FI91、FI92 控制总强度有界的累积插入。FI94、FI95 以足以支付四体积的误差，排除平均作用过大的长连通块单独承担热共振的分支。

尚未控制不同热圆在共同预测器下的带符号差，也未证明单尺度 32 的真上端或下端。文末 §14 列明反查、限序和复算对象。

## 1　普通转移的一步和桥

空间正边集合 \(\mathcal E\)，\(q=|\mathcal E|=3V_s\)，空间三个周期至少四格。空间片为 \(\mathcal X=(S^3)^q\subset\mathbb R^{D}\)，\(D=4q\)，底测度是乘积概率 Haar \(dX\)。写 \(V\) 为全部磁面价的和，\(M=e^{-\beta V/2}\)，\(\Pi\) 为全片 Gauss 平均。对 \(0<s\le1\) 记
\[
 G_s(z)=(\beta/(2\pi s))^{D/2}\exp[-\beta |z|^2/(2s)],
 \quad B(X,Y)=M(X)G_1(X-Y)M(Y),\quad
 \lambda=\|B\|,\quad T=B\Pi/\lambda .
 \tag{FI1}
\]
\(B\) 比未规范平均的一步仅多一个共同常数。卷积正性、对易性和首根简单性可由 [#69 TRANSFER §1](../../2026-12-12/variance69/TRANSFER.md) 得到。也可将 \(e^{\beta X\cdot Y}\) 逐次幂展开得到正性。严格正核的首函数 \(\psi>0\) 规不变。以下算子序限于 Gauss 空间，取 \(Tf_i=\rho_i f_i,\ \rho_0=1,\ f_0=\psi,\ K_r=\operatorname{Tr}T^r\)。固定有限格上有光滑核和光滑的正首函数。先在实函数上作二次型计算，复化时用 Hermitian 形式。

给定原缝的两张片与这步的时间键，将后一片用时间键搬到前一片的框架，所得两片记作 \(X,Y\)。选择
\[
 w=s(1-s),\qquad v=w/\beta,\qquad
 U=(1-s)X+sY,\qquad Z=U+\sqrt v\,N,\quad N\sim N(0,I_D)
 \tag{FI2}
\]
其中噪声与原场独立。由 \(G_s(z-X)G_{1-s}(Y-z)/G_1(Y-X)\) 得这份条件密度。这是 [#64 BRIDGE P1–P2](../../2026-12-12/innovations64/BRIDGE.md) 的单臂单步形式。令 \(\mathcal T_s[F]\) 表示在 \(B/\lambda\) 中给 \(X,Y\) 对噪声取 \(F(X,Y,Z)\) 的条件平均，再作两端 Gauss 压缩。若读数只依赖 \(Z\)，则
\[
 H_{s,f}(z)=\int G_s(z-X)M(X) f(X)\,dX,\qquad
 \langle f,\mathcal T_s[F]l\rangle
     =\lambda^{-1}\int \overline{H_{s,f}}\,H_{1-s,l}F\,dz .
 \tag{FI3}
\]
特别 \(\mathcal T_s[1]=T\)。真实闭合在这步以外。对任意普通 \(r\) 步圆，\(\operatorname{Tr}T^{r-1}\mathcal T_s[F]/K_r\) 就是 FI2 的原圆读数。取一处平移闭合时在迹中另插该平移。此处两端投影合法，因为试验随共同的顶点规变协变，噪声律正交不变。没有在中间把两端分别随机旋转。

给定任一光滑、严格正、规不变的实 \(g\)，缩写
\[
 H=H_{s,g},\quad W=H_{1-s,g},\quad
 p_s^g=\frac{HW}{\lambda\langle g,Tg\rangle},\quad
 u_{s,f}=\frac{H_{s,f}}{H},\quad
 d_s=\tfrac12\log(W/H),\quad r_g=Tg/g .
 \tag{FI4}
\]
\(p_s^g\) 是以 \(g(X)B(X,Y)g(Y)\) 正规化作端点律的桥片密度。\(g=\psi\) 时记成 \(p_s^\infty\)。梯度与 Laplace 均作用在 \(z\in\mathbb R^D\)。

正向热方程 \(\partial_s H=\Delta H/(2\beta)\)、反向热方程 \(\partial_s W=-\Delta W/(2\beta)\) 给出
\[
 \begin{split}
 -\beta\frac{d}{ds}\frac1\lambda\int HW |u_{s,f}|^2
      &=\frac1\lambda\int HW|\nabla u_{s,f}|^2,\\
 \frac1\lambda\int_0^1\!\int HW|\nabla u_{s,f}|^2
      &=\beta\langle f,D_g f\rangle,\qquad
 D_g=r_g-T r_g^{-1}T\succeq0 .
 \end{split}\tag{FI5}
\]
第二行把 \(r_g\) 当乘法算子。确实在 \(s=0\) 时第一行的积分量为 \(\int r_g |f|^2dX\)，在 \(s=1\) 时为 \(\int |Tf|^2/r_g\,dX\)。可先取光滑 \(f\)。沿 FI2，左端比值在 \(s\downarrow0\) 时趋于 \(f(X)/g(X)\)，右端比值在 \(s\uparrow1\) 时趋于 \(Tf(Y)/Tg(Y)\)，且比值有界。前者也可用条件期望的最优平方预测与连续延拓。再由稠密性延至 \(L^2\)。\(D_\psi=I-T^2\)。

## 2　端点回收全部磁面

定义两个标量
\[
 J[p]=-\Delta\sqrt p/\sqrt p,\qquad
 \widehat U_g(z)=E_g[U\mid Z=z]=z+v\nabla\log p_s^g(z).
 \tag{FI6}
\]
\(E_g\) 用 FI4 的端点律。定义插入算子
\[
 \mathcal A_g=
  \int_0^1\mathcal T_s\left[
    \frac{3q v-|U-\widehat U_g(Z)|^2}{4w^2}\right]ds .
 \tag{FI7}
\]
先在给定端点下对高斯噪声积分。积分按两端等长截断取限。对本文实际使用的 \(g\)，§2.2 给绝对收敛和体积一致的截断精度。由于反射 \(s\leftrightarrow1-s\) 及 \(X\leftrightarrow Y\)，整个插入自伴。

有限格上存在一个实常数 \(c_g\) 使
\[
 \boxed{\displaystyle
 \partial_\beta T=\mathcal A_g+
        \frac{(\log r_g)T+T(\log r_g)}{2\beta}
        +c_g T+R_g,\qquad
            -D_g/(2\beta)\preceq R_g\preceq D_g/(2\beta).}
 \tag{FI8}
\]
左边只求原转移的导数，选 \(g\) 时不对 \(g\) 求导。\(c_g\) 在普通热均值中心化后消去。特别 \(g=\psi\) 时 \(\log r_g=0,\ R_g\psi=0,\ c_g=-\langle\psi,\mathcal A_g\psi\rangle\)。

### 2.1　恒等式和端点值

取实 \(f\)，\(u=u_{s,f},\ l=u_{1-s,f}\)，记
\[
 C_f=\lambda^{-1}\int\nabla(Hu)\cdot\nabla(Wl)\,dz .
\]
由欧氏卷积 \(C_f\) 与 \(s\) 无关。热核参数导数为 \(\partial_\beta G_1=-\Delta G_1/(2\beta^2)\)，因此
\[
 \langle f,\partial_\beta T f\rangle
  =\frac{C_f}{2\beta^2}-\langle f,V T f\rangle
                   -(\partial_\beta\log\lambda)\langle f,T f\rangle .
 \tag{FI9}
\]
在 \(0<s<1\) 有
\[
 C_f=\frac1\lambda\int HW\nabla u\cdot\nabla l
 +2\langle f,\mathcal T_s[J[p_s^g]]f\rangle
 -2\beta\frac d{ds}\langle f,\mathcal T_s[d_s]f\rangle .
 \tag{FI10}
\]
为查符号，展开左式时把含 \(\nabla(ul)\) 的一半分部积分，得到标量项 \(b=-(\Delta H/H+\Delta W/W)/2\)，和交叉项
\(HW(l\nabla u-u\nabla l)\cdot\nabla d_s\)。对 \(Hu,Wl\) 作热微分，交叉项积分等于 \(-2\beta\) 倍最后一个期望的导数，另加 \(HWul(2\beta\partial_s d_s+2|\nabla d_s|^2)\) 的积分，均除 \(\lambda\)。用 \(2\beta\partial_s d_s=b,\ b+|\nabla d_s|^2=J[p_s^g]\) 得 FI10。紧内区间所有分部积分由高斯尾保证。

在给定 \(X,Y\) 后，
\[
 E_N d_s(Z)=c(s)+\tfrac12\big[\beta V(X)+\log r_g(X)\big]+o(1)
                       \qquad (s\downarrow0) .
 \tag{FI11}
\]
\(c(s)\) 与两端无关，\(s\uparrow1\) 时用负号、\(1-s\) 及 \(Y\)。这里先固定有限格，误差对两端一致。具体地，对 \(|N|\le s^{-1/10}\)，在每个 \(X_e\) 的三维切平面取正规坐标并按 \(\sqrt{s/\beta}\) 缩放。法向误差为坐标平方阶。以缩放坐标长度 \(3s^{-1/10}\) 截断，指数的误差 \(O_\beta(s^{1/2-3/10})\)，其余部分由高斯尾相对控制。于是
\[
 \log H(Z)=\log[M(X)g(X)]
 +\tfrac q2\log(\beta/(2\pi s))-q\log(2\pi^2)
 -\tfrac12\sum_e(X_e\cdot N_e)^2+o(1).
\]
这也由逐边写 \(|z-x|^2=(|z|-1)^2+|z||z/|z|-x|^2\) 直接得到。另一端 \(W(Z)\to\lambda T g(X)/M(X)\)。坏噪声上 \(|\log H|+|\log W|\le C_{\rm 格}(1+s^{-1})(1+|N|^2)\)，由紧端点和正的积分权得到。取期望即证 FI11。

将 FI10 在 \([\delta,1-\delta]\) 积分，再送 \(\delta\downarrow0\)。FI11 的边界项在 FI9 中给 \(+\langle f,V T f\rangle\) 和 FI8 的反对易项，共同标量先保留。第一项产生
\[
 \langle f,R_g f\rangle
      =\frac{1}{2\beta^2\lambda}\int_0^1\!\int
                     HW\,\nabla u_{s,f}\cdot\nabla u_{1-s,f}\,dz\,ds .
 \tag{FI12}
\]
Cauchy、反射及 FI5 正好给 FI8 的两侧算子序。这里没有假定交叉项为正。

对任意固定目标 \(U\)，用 FI6 和标准高斯分部积分，
\[
 4 E_N J[p_s^g]\big(U+\sqrt v N\big)
     =D/v-v^{-2}E_N|U-\widehat U_g(U+\sqrt v N)|^2 .
 \tag{FI13}
\]
因为 \(4J=-2\Delta\log p-|\nabla\log p|^2\)。故 \(\beta^{-2}\mathcal T_s[J]\) 与 FI7 的被积算子只差 \(q T/(4\beta w)\)。这个标量单独积分会发散。把相同截断下的各公共标量合并后，用 \(f=\psi\) 的 FI9–FI12 确定其有限极限 \(c_g\)。其它 \(f\) 使用同一个值。极化即得 FI8，包括重根间的元。作为常数核对，由 FI11 中
\(2c(s)=\log\lambda-(q/2)\log(\beta/(2\pi s))+q\log(2\pi^2)+q/2+o(1)\)，
以及 \(\int_\delta^{1-\delta} ds/[s(1-s)]=2\log((1-\delta)/\delta)\)，得到
\[
 c_g=\beta^{-1}\left[\log\lambda-\tfrac q2\log(\beta/(2\pi))
                         +q\log(2\pi^2)+q/2\right]-\partial_\beta\log\lambda .
\]
这与 \(g\) 的选择无关。

### 2.2　物理体积和端点

以下端点估计也适用于把 FI6 的参考换成真实 \(r\ge2\) 步圆或其平移闭合，或这些正端点律的任意有限混合。取 \(g=\psi\)，或 §3 的 \(g_k\)。对 \(\beta\ge1\)，任意实际 \(X,Y\)，若 \(s\) 小于某个绝对常数，则
\[
 \left| E_N|U-\widehat U_g(Z)|^2-3q v\right|
          \le Cq(s\sqrt v+s^2).
 \tag{FI14}
\]
同式适用于另一端。若只读其中一根边，把右端及主项中的 \(q\) 换成一。这里用的是**预测误差的条件均值**，逐样本的绝对误差无需有这种阶数。

证明仅需端点密度除去 \(G_1(Y-X)\) 后每根边的对数梯度至多 \(C\beta\)。一根边的四份磁面和一份电面给此界。对 \(\psi\) 用正核首根方程，对 \(g_k\) 用闭核对角的两端。其余圆上保留一步，补弧端点至多各微分一格。正平均与规变平均不增上端。固定 \(Z=z\)、右端及其他边后，左端一根的密度正比于
\[
   \exp[t\,u\cdot X_e]\eta(X_e),\qquad
   u=z_e/|z_e|,\quad t=\beta |z_e|/s,\quad
   |\nabla\log\eta|\le C\beta .
\]
当 \(|z_e|\ge1/2\) 时，沿 \(u\) 与任一正交基向量的旋转分部给切向均值至多 \(C\beta/t\)。沿极角 \(\theta\) 对 \(\sin^3\theta\,e^{t\cos\theta}\eta\) 分部得
\(t E\sin^2\theta\le 3+C\beta\sqrt{E\sin^2\theta}\)。反半球概率至多 \(C e^{C\pi\beta-t/2}\)，用 \(\cos\theta\ge1/2\) 的球帽下界即可。所以
\(1-E\cos\theta\le C(t^{-1}+\beta^2/t^2)\)，\(|(\widehat U_g)_e-u|\le Cs\)。
外部实际的 \(Z_e\) 满足 \(\Pr(|Z_e|<1/2)\le C e^{-c\beta/s}\)。单位化映射在 \(X_e\) 的一阶项为正交切投影 \(P_{X_e}\)，二阶误差在 \(L^2\) 为 \(O(s)\)。故
\[
  (\widehat U_g)_e(Z)-U_e=\sqrt v\,P_{X_e}N_e+O_{L^2}(s).
\]
取平方得 FI14。对任意固定光滑正 \(g\) 在固定格的收敛证明允许常数依赖 \(g\)。

FI7 丢去两端各 \(\delta\) 的算子范数误差至多 \(Cq(\sqrt{\delta/\beta}+\delta)\)，用正核 \(B/\lambda\) 支配即可。固定物理盒、基准时长 \(\ell\asymp a^{-1}\) 时取 \(\delta=\ell^{-10}\)，乘 \(\ell\) 后仍为 \(o(1)\)。若逐边平均，可均匀抽一根边并乘 \(q\)。估计没有保证方差小。

## 3　热压缩、共振和单片参考

### 3.1　整段导数与普通单片

真空参考下由 FI12 把梯度看成到一个共同 Hilbert 空间的算子，再在该空间反射 \(s\mapsto1-s\)。其模的平方由 FI5 给出。于是 \(R_\psi=(I-T^2)^{1/2}C(I-T^2)^{1/2}/(2\beta)\)，\(\|C\|\le1\)。任意 \(m\ge8\) 满足
\[
 \left\|\partial_\beta T^m-
    \sum_{j=0}^{m-1}T^j(\mathcal A_\psi+c_\psi T)T^{m-1-j}
          \right\|_1\le C_1 K_{\lfloor m/4\rfloor}/\beta .
 \tag{FI15}
\]
其中 \(\|\cdot\|_1\) 为迹范数。逐根有 \(\|T^r(I-T^2)^{1/2}\|\le(r+1)^{-1/2}\)。从两端幂较大的一侧先拆出 \(\lfloor m/4\rfloor\) 步付迹范数，再用
\(\sum_{j=0}^{m-1}[(j+1)(m-j)]^{-1/2}\le C\)。故 FI15 可配任意范数至多一的迹测试，包括不对易的测试。

现在选偶数 \(k\ge4\)，只用一张普通 \(k\) 步圆上的**单片密度**，
\[
 g_k(X)=\sqrt{T^k(X,X)/K_k},\qquad
 E_k=\sum_i(-\log\rho_i)\rho_i^k\le 2K_{k/2}/(e k).
\]
用这份密度的逐点正平方根乘在两端，中间放一条原缝即可计算 \(\widehat U_{g_k}\)。该辅助端点律一般不同于 \(k\) 步圆的相邻片律。对某个共同 \(c_k=c_{g_k}\)，有
\[
 \boxed{\quad
 \|T^{k/2}(\partial_\beta T-\mathcal A_{g_k}-c_kT)T^{k/2}\|_1
                       \le 3 E_k/\beta .\quad}                   \tag{FI16}
\]
在固定物理盒及紧裸位移段上，取 \(k\asymp\ell\) 等于基准时长的一个固定正比例，使用 [#91 R1 的原热迹输入](../../2026-12-13/physical-renorm91/SCALING.md)。右边乘 \(\ell\) 后为 \(O(1/\beta)\)。这已经控制整个低能空间的算子范数，例如在 \(\rho_i\ge e^{-C_0/\ell}\) 的投影内只需另乘 \(e^{C_0 k/\ell}\)。

证明记 \(g=g_k,\ r=r_g\)。由 \(T\) 的真正核和向量三角不等式，
\[
 r(X)\ \ge\
 \frac{\big(\sum_i\rho_i^{k+2}|f_i(X)|^2\big)^{1/2}}
      {\big(\sum_i\rho_i^k|f_i(X)|^2\big)^{1/2}} .
\]
在右边取对数再用 Jensen，得 \(K_k\int g^2(\log r)_-\le E_k\)。由 \(\int g^2r=\langle g,Tg\rangle\le1\) 有 \(K_k\int g^2|\log r|\le 2E_k\)。另一方面，
\[
 \operatorname{Tr}T^k D_g
   =K_k\int g^2r-\int\frac{\sum_i\rho_i^{k+2}|f_i|^2}{r}
   \le K_k-K_{k+1}^2/K_k\le 2E_k .                              \tag{FI17}
\]
中间用 Cauchy 配 \(\sqrt r\,\rho_i^{k/2}f_i\) 和 \(\rho_i^{k/2+1}f_i/\sqrt r\)。将 FI8 左右各乘 \(T^{k/2}\)。对数乘法的正负部各取迹，余项用算子序及 FI17，得 FI16。

### 3.2　正协方差窗口

明确核对 [#128 B31、B47](../physical-probe128/README.md) 所需的非对角项。对 \(Z\) 置
\[
 Z^\circ=Z-\frac{\operatorname{Tr}T^{\ell-1}Z}{K_\ell}T,\quad
 \mathcal W_D(Z;c)^{1/2}=
 \frac1{\sqrt{K_\ell}}\left\|
 D^{1/2}\sum_{|j|\le\ell/8}c_j
  T^{\ell/4-1/2+j} Z^\circ T^{\ell/4-1/2-j}
 \right\|_{\rm HS}.                                               \tag{FI18}
\]
这里 \(D\) 暂指与 \(T\) 对易的平移正权，\(0\le D\le2I\)。幂只按谱用，平方展开后即为 B31 的权。按 B31 取实系数 \(\sum c_j=1\)，在 \(Z=\partial_\beta T\) 时，\(\mathcal W_D=V_s^2\mathcal V_D\)。若 \(k\) 为不超过 \(\ell/8\) 的最大偶数，两侧最小幂都至少 \(k/2\)。故
\[
 \ell\left|\mathcal W_D(\partial_\beta T;c)^{1/2}
          -\mathcal W_D(\mathcal A_{g_k};c)^{1/2}\right|
   \le C\left(\sum_j |c_j|\right)\ell E_k/\beta .
 \tag{FI19}
\]
确实未中心化的误差取 FI16。中心化再多一个标量，绝对值至多 \(3E_k/(\beta K_\ell)\)，乘 \(T^{\ell/2}\) 的 Hilbert–Schmidt 范数为 \(\sqrt{K_\ell}\)。在共同谱基中保留任意指定的一批矩阵元仍成立，特别可保留 \(|\ell\log(\rho_i/\rho_j)|\le\eta\) 的**全部**近共振，不需要根间距下界。右边乘积只用固定系数预算。此式在紧裸位移段积分仍为 \(o(1)\)。它不把 B32 从 \(0\) 到 \(\beta_*\) 的整个区间当作一个紧裸位移段。

## 4　直接使用原热圆的 Fisher 信息

FI16 的辅助参考有整块算子控制。若只要迹，可令预测器为原圆自身的条件均值。此节给另一项非负的精确损失，随原限序消失。允许另插一条固定平移 \(\tau\) 作闭合。记
\[
 K_{r,\tau}=\operatorname{Tr}S_\tau T^r,\quad
 0<K_{r,\tau}\le K_r,\qquad
 p_s^{r,\tau}=\text{该圆上 FI2 的桥片密度}.
\]
恒等平移时省略 \(\tau\)。正性由原格逐点核给出。平移可按择定的整步随细格逼近。定义
\[
 \mathcal I(p)=\int p|\nabla\log p|^2,\qquad
 \mathcal I(p\mid q)=\int p|\nabla\log(p/q)|^2 .
\]

### 4.1　按一格支付条件熵

记 \(P\) 是 \(B/\lambda\) 经 \(\psi\) 的 Doob 变换，平稳律 \(\pi=\psi^2dX\)。令 \(p_j^{\rm G}(X,Y)\) 为 \(P^j\Pi\) 相对于 \(\pi\) 的核。这里 \(P\) 在未投影片上行走，闭合弧保留投影。以时间规对齐实际原边后，\(r\) 圆一段 \(j<r\) 步的弧，相对 \(P\) 的平稳弧密度为 \(p_{r-j}^{\rm G}(X_j,\tau X_0)/K_{r,\tau}\)，平移方向按此定义。写 \(D(j)\) 为这段相对熵。特别
\[
 0\le d_{r,\tau}=D(1)-D(0)
       \le \frac1j\log\frac{K_{r-j}}{K_{r,\tau}},\qquad 1\le j<r .
 \tag{FI20}
\]
弧可用相同规则从任意层开始。确实积分去首片，由平移对易、Gauss 投影幂等和可逆性得到同一份短弧律。相对熵链式法则把每个增量写成给全部过去的下一步相对 \(P\) 的平均条件熵，只给当前片时为 \(d_{r,\tau}\)。凸性给 \(j d_{r,\tau}\le D(j)-D(0)\)。反过来用正谱的对角 Cauchy 把 \(p_{r-j}^{\rm G}(X_j,\tau X_0)\) 上控为两端对角几何平均。两端边缘同为 \(\pi_{r,\tau}\)，且对角平移不变。由
\(\int \log p_{r-j}^{\rm G}(X,X)d\pi_{r,\tau}\le D(0)+\log K_{r-j}\)
即得 FI20。相对熵使用真空链只在固定有限格作比较。

片内的整个空间梯度满足
\[
 \int_0^1 \mathcal I(p_s^{r,\tau}\mid p_s^\infty)\,ds
                  \le 8\beta d_{r,\tau}.                        \tag{FI21}
\]
为证，写 \(F(X,Y)=p_{r-1}^{\rm G}(Y,\tau X)/K_{r,\tau}\)，它是这一步相对真空缝的密度。真空下，给 \(Z=z\) 后 \(X,Y\) 独立。保留 \(X\)，将 \(F\) 中的 \(Y\) 按真空后验平均为 \(F_s(X,z)\)。此时
\[
 \int_0^1 E_{r,\tau}|\nabla_z\log F_s(X,Z)|^2\,ds
       =2\beta\,[D(1)-D(0)].                                    \tag{FI22}
\]
确实 \(F_s\) 是两份反向热解的商，分母 \(W=H_{1-s,\psi}\)。对
\(\lambda^{-1}\int M(X)\psi(X)G_s(z-X)W(z) F_s\log F_s\,dX\,dz\)
求导和分部积分，得右侧被积量 \(E_{r,\tau}|\nabla\log F_s|^2/(2\beta)\)。端点依次是 \(D(0),D(1)\)，每一固定格的 \(F\) 有正上下端。只保留 \(Y\) 得相同的预算，记相应商为 \(F_s'(Y,z)\)。这次的撇号标记另一方向。由条件独立，\(\nabla\log(p_s^{r,\tau}/p_s^\infty)\) 正是给定 \(Z\) 后 \(\nabla\log F_s+\nabla\log F_s'\) 的圆上条件均值。两项各负责一个高斯核的对数导数减真空值。Jensen 和两项平方给 FI21。没有将 \(X,Y\) 在有限热圆的桥片后设成独立。

### 4.2　完整响应及共同预测器

用
\[
 4\int(p-q)J[q]=\mathcal I(p)-\mathcal I(q)-\mathcal I(p\mid q)
 \tag{FI23}
\]
及真空参考的 FI8、FI13，得到
\[
 \boxed{\begin{split}
 \frac1r\partial_\beta K_{r,\tau}
 &=\frac{K_{r,\tau}}{4\beta^2}
     \int_0^1 [\mathcal I(p_s^{r,\tau})-\mathcal I(p_s^\infty)]\,ds
       +\epsilon_{r,\tau},\\
 |\epsilon_{r,\tau}|
 &\le \frac{K_{r-1}-K_{r+1}}{2\beta}
   +\frac{2K_{r,\tau}}{\beta j}
      \log(K_{r-j}/K_{r,\tau}) .
 \end{split}}                                                    \tag{FI24}
\]
第一笔上端只用平移共同谱基上的 FI8 对角估计，第二笔来自 FI20–FI21。FI23 由分部积分得。注意 FI24 的**差**先在相同 \(s\) 取，个别 Fisher 信息积分在端点发散。若 \(j=\lfloor r/2\rfloor,\ r\ge8\)，有 \(r|\epsilon_{r,\tau}|\le C K_{\lfloor r/2\rfloor}/\beta\)，用 \(\max_{0\le v\le1}v^{\lceil r/2\rceil-1}(1-v^2)\le C/r\) 和 \(w\log(1/w)\le1/e\)。这不假设 \(K_{r,\tau}\) 有统一正下端。

固定有限个普通圆，长度 \(r_i\asymp\ell\)，源 \(i\) 的预测风险写作
\[
 \mathscr R_i(s,m)= E_i |U-m(Z)|^2,\qquad
 m_i(z)=E_i[U\mid Z=z],\qquad p_i(z)=p_s^{r_i}(z).
\]
此处 \(i\) 为来源。按固定正比例 \(\theta_i\) 混合，记 \(p_*=\sum\theta_i p_i,\ m_*(z)=E_*[U\mid Z=z]\)。恰有
\[
 \begin{split}
 \mathcal I(p_i)&=D/v-\mathscr R_i(s,m_i)/v^2,\\
 \mathscr R_i(s,m_*)-\mathscr R_i(s,m_i)
       &=v^2\mathcal I(p_i\mid p_*),\\
 \sum_i\theta_i\mathcal I(p_i\mid p_*)
       &=\sum_i\theta_i\mathcal I(p_i\mid p_s^\infty)
          -\mathcal I(p_*\mid p_s^\infty) .
 \end{split}                                                     \tag{FI25}
\]
第一行由噪声全方差或 FI13，第二行由平方预测正交性，第三行展开平方即可。因而
\[
 0\le \ell\int_0^1
 \frac{\mathscr R_i(s,m_*)-\mathscr R_i(s,m_i)}{w^2}\,ds
       \le\frac{8\ell}{\theta_i\beta}\sum_j\theta_j d_{r_j}
       =O_{\rm 前缀}(1/\beta).                                    \tag{FI26}
\]
所有 \(\mathscr R\) 已对 \(q\) 根边求和。右端不含格点体积。若只看这个非负的来源增益就无法给出热响应。真正要比较的是在同一预测器下两个来源的总风险之差。FI16 给另一种公共选择 \(m=\widehat U_{g_k}\)，取 \(k\le\min_i(r_i-1)\) 且 \(k\asymp\ell\)。两种做法都只要原普通圆。后者不需要先生成不同来源的混合读数。

### 4.3　回到原限序

以 [#117 A20](../physical-action117/README.md) 的格数和坐标 \(x=\log(u/u_0)\) 工作，沿同一有限格 \(\beta=B_{N_{\rm fine},p}-c_G x\)，空间 \(u(4,8,32)\)，\(r_t=t\ell\)，先固定有限个正整数 \(t\) 及 \(n\)，\(u_n=2^nu_0\)。在同一表单位上，立方首指数 \(b_n=u_n^4P(\infty,u_n(1,1,1))\)，其中 \(P\) 按 #115 的共同四维无限压强减法定义。用 \(\mathscr R_t\) 表示时长 \(r_t\) 的风险。可取 FI25 的 \(m_*\)、FI16 的 \(\widehat U_{g_k}\)，或各自最优 \(m_t\)。有
\[
 I_t(n)=\lim_{\rm orig}\int_0^{n\log 2}
    \frac{c_G\ell}{4}\int_0^1
       \frac{\mathscr R_t(s,m)-\mathscr R_1(s,m)}{s^2(1-s)^2}\,ds\,dx .
 \tag{FI27}
\]
实际先在原格求导和积分，FI24–FI26 或 FI16 给紧段误差 \(o(1)\)，再按所述顺序取限。因 \(\beta\) 是 \(x\) 的减函数，FI27 的符号为正。设 \(k_t(n)\) 为原表上该形状的真空归一热迹，写
\[
 Y_n=\log(k_1^2/k_2),\quad J_n^*=\log(k_1 k_3/k_2^2),
 \quad F_m(n)=\log k_1-m^{-1}\log k_m.
\]
则
\[
 Y_n=Y_0-2I_2(n),\qquad
 J_n^*=J_0^*+3I_3(n)-4I_2(n),\qquad
 F_m(n)=F_m(0)-I_m(n).                                          \tag{FI28}
\]
没有对随 \(x\) 改变的预测器求导。这里 \(X_n=e^{Y_n}=k_1^2/k_2\)。由 [#116 S1](../physical-spectra116/RECORDS.md)，\(e^{Y_n}(e^{J_n^*}-1)\) 全尾有界等价于 \(X_nJ_n=O(1)\)，其中 \(J_n=\log(\sqrt{k_1k_{32}}/k_{33/2})\)。同时
\[
 0\le Y_n-F_m(n)-\log(k_1/k_2)=m^{-1}\log k_m\le Y_n/m .
 \tag{FI29}
\]
逐层允许先选一个有限 \(m\) 使右边足够小。若还有 \(\log(k_1/k_2)\to0\)，在 [#115 L1、L8](../physical-scaling115/CLOSE.md) 的同一标记、实表、共同减法与原相接口下，得到立方首指数 \(b_n\to0\) 和严格初值。FI27 不给出这两个冷端判断的决定性符号。

### 4.4　另一种正闭合

若 \(\tau\) 为一条平移缝，记 \(a_\tau=K_{\ell,\tau}/K_\ell\)。取普通圆和该闭合的共同等权预测器。FI24–FI26 还给
\[
 \partial_x a_\tau
   = \frac{c_G\ell\,a_\tau}{4}\int_0^1
          \frac{\mathscr R_\tau(s,m_*)-\mathscr R_1(s,m_*)}{w^2}\,ds
       +O_{\rm 前缀}(1/\beta).
 \tag{FI30}
\]
这里同样要求固定物理前缀，并保留 \(a_\tau\) 权。FI20 中可能很大的 \(\log(1/a_\tau)\) 已乘 \(a_\tau\)。若只用最优预测器则由 FI24 直接得到。公式用于检验实际平移闭合增量，未在裸参数全程或极小闭合比下交换对数与极限。下节给一条不需要从热端开始积分的独立判据。

## 5　同一桥片的能量和比较

本节另取 \(g=\psi\)。在有限原格上，这指普通真空转移的正首函数，只是一个可由本格原作用确定的辅助量。它没有指定无限体积相。对每个 \(s\in(0,1)\)，用 \(p=p_s^\infty\)，定义
\[
 L_s=-p^{-1}\operatorname{div}(p\nabla)
 \quad\text{于 }L^2(p\,dz),\qquad
 \sqrt p\,L_s\,(\sqrt p)^{-1}=-\Delta-J[p].
 \tag{FI31}
\]
用平方梯度型的闭包。只保留规不变函数。另可指定平移标记的任意集合 \(\mathcal M\)，需要时再指定中心角色。在零动量平凡角色内可同时从 \(T\) 去首根，从 \(L_s\) 去常数。未指定标记时不作删减。右式在乘法变换后是普通 Euclidean Schrödinger 算子。高斯卷积项
\[
 \nabla\log p= (E[U\mid Z]-Z)/v,\qquad
 \nabla^2\log p=-I/v+\Sigma_s/v^2,\quad
 \Sigma_s=\operatorname{Cov}(U\mid Z)
\]
有 \(|U|\le\sqrt q\)。故 \(-J[p]=\Delta\log p/2+|\nabla\log p|^2/4\) 在无穷处至少为 \(c_{s,\rm 格}|z|^2-C_{s,\rm 格}\)。二次型有紧嵌入，因球外由二次势控制，球内用通常的 \(H^1\) 紧性。因此 \(L_s\) 有离散非负谱，零根仅常数。各标记内的变分根可测，例如把可数光滑紧支测试作群平均和标记投影，逐个用极小极大式。记其升序为 \(\lambda_j(s;\mathcal M)\)，原转移同一标记集的升序格能量为 \(e_j(\mathcal M)=-\log\rho_j\)。

### 5.1　一次控制整列

每个正整数 \(m\) 均有
\[
 \boxed{\quad
  2\beta\sum_{j=1}^m e_j(\mathcal M)
       \ge \int_0^1\sum_{j=1}^m\lambda_j(s;\mathcal M)\,ds .
       \quad}                                                     \tag{FI32}
\]
取同一标记集的前 \(m\) 个归一化本征函数，定义
\[
 C_{ij}(s)=\int p_s^\infty\overline{u_{s,f_i}}u_{s,f_j},\qquad
 D_{ij}(s)=\int p_s^\infty\overline{\nabla u_{s,f_i}}\cdot\nabla u_{s,f_j}.
\]
FI5 给 \(-\beta C'=D,\ C(0)=I,\ C(1)=\operatorname{diag}(\rho_i^2)\)。特别 \(C(s)\) 正定。每个比值在桥片上保持原标记，因为核及噪声协变。若去首根，它还与常数正交，由 \(\int p_s^\infty u_{s,f_i}=\langle \psi,T f_i\rangle\) 可见。按 \(C^{-1/2}\) 正交化后，这 \(m\) 个函数的平方梯度和为
\(\operatorname{Tr}C^{-1}D=-\beta(\log\det C)'\)。
在 \(L_s\) 的本征基展开，前面各根的总占用数不超过一且和为 \(m\)，故不小于最小的 \(m\) 根之和。积分即得 FI32。这里既没有假定这些本征函数仍是 \(L_s\) 的本征函数，也未假定不同 \(s\) 的生成元彼此对易。

由 FI32 得到正热和上端。对任意 \(t>0\)，
\[
 \sum_{j\in\mathcal M}\rho_j^t
   \le\sum_{j\ge1}\exp\left(-\frac{t}{2\beta}
                   \int_0^1\lambda_j(s;\mathcal M)\,ds\right)
   \le\int_0^1\operatorname{Tr}_{\mathcal M}e^{-t L_s/(2\beta)}ds .
 \tag{FI33}
\]
第一步在两边能量升序上用
\(\sum_j(b-x_j)_+=\sup_{m\ge0}(mb-\sum_{j\le m}x_j)\)，再以 \(t^2e^{-tb}db\) 积分。第二步是 Jensen。允许右端无穷。若右侧取全谱并包括常数、\(t=\ell\)，在 \(u_n(4,8,32)\) 的全尾有一致的先原限序下极限上端，则 \(K_n(1)\) 全尾有界，直接给 S1。若在某固定立方 \(T_*\) 用时长 \(T_*/2^{19}\) 有原下极限至多 2，则沿 [#88 (53)](../../2026-12-13/physical-scale88/CUBIC.md) 的全部纸面输入也给严格初值。

### 5.2　有限单尺度 32

只在 [#114 的同表标记分支](../physical-boundary114/README.md) 及 单尺度 32 的全部实表输入（项目既有的 `SpecAudit` 内 `Scale114` 说明稿，SHA256 `ac926871253e950479ff7d77f8ca604ead5a01f1a71f78132b15dccb344a3c39`，底库另存） 下使用。固定 \(Z>0,\ Y\ge7Z,\ \rho=100/121,\ a_*=2^{-256}(1-\rho)^{32}\)。取有限正上端 \(F\ge A(Y/6)=M(\rho Y/6;Y/6,Y/6)\)。这里 \(M\) 收三维标记向量非零的热和，第三空间边固定为 \(Z\)。可用 FI33 给一个充分上端。选整数 \(j\ge0\) 满足 \(j+1>31\log(F/a_*)\)，固定 \(x\ge4\cdot6^jY\)。以该表单位的格距记作 \(a_{\rm tab}\)，即长度 \(x\) 的整格数乘 \(a_{\rm tab}\) 趋于 \(x\)。令
\[
 \mathcal M_x=\{m_x\ne0\},\qquad
 \Lambda_x=\int_0^1\lambda_1(s;\mathcal M_x)\,ds .
\]
在每一原格取实际有限平移角色，保留三维的其余标记及所有电扇区。于是
\[
 \boxed{\quad
  \liminf_{\rm 同表}\liminf_{\rm orig}
       \frac{Y\,\Lambda_x}{2\beta a_{\rm tab}}\ \ge32
       \quad\Longrightarrow\quad Y e_*(x,Y,Z)\ge32 .
       \quad}                                                     \tag{FI34}
\]
确实先保留任一个非零纵整数的极限副本。充分细格后其有限标记非零。对该格的 FI32 取 \(m=1\)，再沿同表过限。剩余表分支的首指数在固定形状趋零，故最终能量与归零能量相同。所有副本均适用。若用 [#110 K42](../physical-cone110/EUCLIDEAN.md)，\(\mathcal M_x\) 可只收 \(1\le |m_x|<\lceil 16x/(\pi Y)\rceil\)，因为更大的极限标记由欧氏锥已经支付。参考热和使用 FI33 时同样先保留有限个带标记副本，再穷尽。有限纵长结论为
\[
        m_G(Z)\ \ge\ \frac{\min(c_*,32\log 2)}{6^jY}>0.             \tag{FI35}
\]
该结论只约束三维标记向量非零的根。定理并未给全零动量加下端。

### 5.3　一条方向相反的必要条件

若某批格上有 \(m\) 个同一标记集中的原根 \(e_i\le C a_{\rm tab}\)，对每个 \(\eta>0\) 写 \(n_\eta(s)\) 为 \(L_s\) 在该标记集内小于等于 \(\eta\) 的根数。由 FI32，
\[
  \int_0^1 (m-n_\eta(s))_+\,ds
       \le \frac{2C m\beta a_{\rm tab}}{\eta}.                    \tag{FI36}
\]
可以先在任意固定形状取固定多份副本，再过原限序。若有平台的许多副本，去掉常数只需扣除首根一份。特别取 \(s\in I_\beta=[\beta^{-2},2\beta^{-2}]\)、\(\eta=\beta^{-1}\)，在这段按长度归一后，缺失比例至多 \(2C\beta^4 a_{\rm tab}\to0\)。虽然这个时间窗在格内很短，物理能量有限要求在该窗的几乎全部位置都能读到相应数目的低方向。这里的 \(L_s\) 是一个三维片上**整个联合密度**的算子。

## 6　低方向要求不同边之间的后验协方差

以下结论限于基本 \(SU(2)\)。本节 \(s\in I_\beta\)，\(v=s(1-s)/\beta\asymp\beta^{-3}\)，\(p=p_s^\infty\)。误差与空间体积和各周期无关。也可以先在任何固定的 \(\beta^{-2}\) 正倍数区间工作。令 \(A_e=-p^{-1}\operatorname{div}_e(p\nabla_e)\)，\(L_s=\sum_e A_e\)。对光滑的规不变 \(f\)，写 \(b_e=\nabla_e f\)，
\[
 B(f)=\sum_e E_p|b_e|^2,\quad
 \mathcal C_s(f)=
      v^{-2}\sum_{e\ne h}\operatorname{Re}E_p
                \langle b_e,(\Sigma_s)_{eh} b_h\rangle .
\]
\(\Sigma_s\) 是给了**全部桥片**之后 \(U\) 的后验协方差，\((\Sigma_s)_{eh}\) 是两个不同原空间边的四乘四块。可由两份给定同一 \(Z\) 的独立端点样本的差积除二得到。定义不含任何给定的转移本征函数。直接对两条不同边各分部一次，得
\[
 \begin{split}
 \|L_s f\|^2&=\mathcal H_s(f)-\mathcal C_s(f),\\
 \mathcal H_s(f)&=\sum_e\|A_e f\|^2+
                  \sum_{e\ne h} E_p\|\nabla_h b_e\|_{\rm HS}^2 .
 \end{split}                                                     \tag{FI37}
\]
这保留了每个单边算子的整个平方。因 \(\nabla_h\nabla_e\log p=(\Sigma_s)_{eh}/v^2\)，交叉项的符号如上。下文证明
\[
 \boxed{\displaystyle
   \mathcal H_s(f)\ge(4/5-o(1))\,B(f).}                           \tag{FI38}
\]
这个下端只来自保持一根边的两个顶点规变及桥的径向宽度。关键是不用任何单边条件 Poincaré 下端去覆盖可能有多个峰的角变量。

### 6.1　固定一根边的两个端点旋转

先取实 \(f\)。对 \(z_e\ne0\) 写 \(u_e=z_e/|z_e|\)，令 \(b_e^\perp\) 是 \(b_e\) 在 \(u_e^\perp\) 的正交投影。若 \(e=xy\)，在 \(x,y\) 分别以 \(a,\bar u_e a u_e\) 同时作无穷小规变，\(a\) 取三根虚单位。该切向量在边 \(e\) 上为零，其余十根邻边上的长度平方和为 \(W_e=\sum_{h\sim e}|z_h|^2\)，邻边只取汇于这两个顶点的其它边。三个切向量两两正交。梯度的等变性给出
\[
  (D b_e)[\delta_a z]\,\bar u_e=[a,b_e\bar u_e],\qquad
 \sum_a |[a,b_e\bar u_e]|^2=8\,|b_e^\perp|^2 .
\]
这里先在给定的 \(z\) 固定三份规变参数，再取方向导数。对这三个正交方向用 Bessel 不等式得
\[
 \sum_{h\sim e}\|\nabla_h b_e\|_{\rm HS}^2
               \ge 8|b_e^\perp|^2/W_e .                          \tag{FI39}
\]
\(W_e=0\) 发生在零测集。实部、虚部分开即得复值版。对于单圆群该交换子恒为零。

记 \(B_\perp=\sum E_p|b_e^\perp|^2,\ H_\times=\sum_{e\ne h}E_p\|\nabla_h b_e\|_{\rm HS}^2\)。给定 \(U\)，由 \(|U_h|\le1\) 和 \(Z=U+\sqrt v N\)，有
\[
 E|Z_h|^2 |b_e^\perp|^2
 \le (1+C\sqrt v) E |b_e^\perp|^2
          + C v^{3/2} E\|\nabla_h b_e\|_{\rm HS}^2,\qquad h\ne e .
\]
确实 \(|Z_h|^2\le 1+\sqrt v+(1+1/\sqrt v)v|N_h|^2\)。高斯分部给
\(E|N_h|^2|F|^2\le8E|F|^2+4v E\|\nabla_h F\|_{\rm HS}^2\)，投影对其它边导数不变。对 FI39 加权 Cauchy，得
\[
 8B_\perp^2\le H_\times
    [10(1+C\sqrt v)B_\perp+C v^{3/2} H_\times],
 \qquad H_\times\ge(4/5-O(\sqrt v)) B_\perp .                    \tag{FI40}
\]
最后一式可先分 \(H_\times\ge B_\perp\) 与其余情形。这一项不能从原空间三维图上的自由梯度不等式得到。

### 6.2　径向分量不能单独承载低能

为说明 FI40 的投影无损，以下对条件于其它 \(Z_h\) 的一根边操作。其条件密度 \(p_e(z)\) 是四维方差 \(v\) 的高斯混合，每个均值的长度在 \([1-2s,1]\)。写 \(z=ru,\ |u|=1\)。两条一致的导数估计是
\[
 |\nabla_{S^3}\log p_e(ru)|\le C\beta,\qquad
  \partial_r\log p_e(ru)=-(r-1)/v+O(\beta)\quad(r\ge1/2).
 \tag{FI41}
\]
第一式沿同一根边同时左转 \(X_e,Y_e,Z_e\)，高斯密度及这根电核不变，剩余梯度由 §2.2 的两端上界支付。第二式由
\((u\cdot(\widehat U_\psi)_e-r)/v\) 和 FI14 证明中逐个 \(z_e\) 的后验估计得到。

在固定 \(u\) 的 \(r\ge1/2\) 部分，把 \(r^3 p_e(ru)\) 正规化，记为 \(\nu_u\)。令 \(t=(r-1)/\sqrt v\)，其对数密度导数是 \(-t+O(\beta\sqrt v)\)，误差趋零。因此对 \(t\ge0\) 右尾至多常数倍当前密度，对 \(t\le0\) 左尾同理。确实比较 \(t\) 和 \(t+h\) 时可在 \(t,h\ge0\) 用 \(\exp(-h^2/2+C\beta\sqrt v h)\)，另一侧相同。积分 \(F(t)-F(0)\) 的平方的导数，再用 Cauchy，给出
\[
  \operatorname{Var}_{\nu_u} F\le C v\int|\partial_r F|^2d\nu_u,
 \qquad
   \int r^{\pm2}d\nu_u=1+O(\sqrt v).                              \tag{FI42}
\]
后者也可直接按 \(t\) 与零点的高斯上、下界积分。小半径部分的 \(r^{-2}\) 权无害。因 \(|U_e|\ge1-2s\)，在 \(r\le1/2\) 有 \(p_e(ru)\le C v^{-2}e^{-c/v}\)。而 FI41 的角导数和总质量给 \(\int_{1/2}^\infty r^3p_e(ru)dr\ge c e^{-C\beta}\)，故加回内段对上述负二矩的影响为 \(o(\sqrt v)\)。

令 \(\bar f_e(ru)=\int f(r'u)d\nu_u(r')\)，暂时省略其它坐标。它在射线上恒定，可在原点截断后取 \(H^1\) 极限，因为维数是四。对角变量求导，除 \(\int\nabla_{S^3} f\,d\nu_u\) 外只多条件协方差 \(\operatorname{Cov}_{\nu_u}(f,\nabla_{S^3}\log p_e)\)。用 FI41–FI42，恢复三维球面因子和 \(r^{-2}\) 得
\[
 \|\nabla_e\bar f_e\|
   \le (1+O(\sqrt v))\|b_e^\perp\|+C\beta\sqrt v\|b_e\|,
 \qquad \|f-\bar f_e\|\le C\sqrt v\|b_e\| .                        \tag{FI43}
\]
第一项中 \(|\nabla_{S^3}f|=r|b_e^\perp|\)，正二矩和负二矩各用一次。第二式在 \(r\ge1/2\) 由 FI42。为补内段，给定混合均值，对 \(F=f-\bar f_e\) 用四维高斯方差上端 \(v E|\nabla_e F|^2\)，得
\(E[{\bf1}_{r<1/2}|F|^2]\le2v E|\nabla_e F|^2+C e^{-c/v}E|F|^2\)。
这里高斯方差上端可逐坐标按 Hermite 多项式展开，正阶系数的平方和不超过乘了总阶数的平方和。再对均值混合，吸收末项，并用 FI43 第一式即可。

将 \(\|b_e\|^2=\langle f-\bar f_e,A_e f\rangle+
\langle\nabla_e \bar f_e,b_e^\perp\rangle\) 取实部相加。若 \(\sum\|A_e f\|^2>B(f)\) 已足够。否则 FI43 给
\[
 B(f)\le (1+O(\sqrt v))B_\perp+
                       O((1+\beta)\sqrt v)\,B(f).
 \tag{FI44}
\]
因 \(\beta\sqrt v=O(\beta^{-1/2})\)，代回 FI40 证明 FI38。计算可先从光滑紧支的规不变函数开始。每个固定格上 \(\nabla\log p\) 至多线性增长，Hessian 有界，光滑的本征函数可用半径 \(R,2R\) 间的截断在 \(L_s\) 图范数逼近。确实截断梯度乘漂移一致有界，误差只留 \(L^2\) 和平方梯度的外尾。对差函数再用 FI37 及 \(\|\Sigma_s\|\le q\) 使二阶项收敛。因此上述算式适用于本征空间及其有限和。

### 6.3　怎样检验这项协方差

在 FI36 的假设下，除 \(I_\beta\) 中相对长度趋零的一份外，存在至少 \((1-o(1))m\) 维同标记的正能子空间，使每个非零 \(f\) 都满足
\[
       \mathcal C_s(f)\ge (4/5-o(1))\, B(f).                       \tag{FI45}
\]
这里若涉及常数，先在两侧一同去掉首根。用 FI36 在该窗取 \(\eta=1/\beta\) 及 Markov 不等式。选 \(L_s\) 的相应低谱，\(\|L_s f\|^2\le\eta B(f)\)，再用 FI37–FI38。即使只保留一条有限物理能量根也有这项要求。它排除了低模的后验信号全由单边协方差提供，或在这些梯度上未除 \(v^2\) 的跨边项相对于 \(B(f)\) 为 \(o(v^2)\) 的分支。未删去共顶点、同磁面或远隔边的交叉项。

反过来，在所需纵向标记内定义
\[
 A_x(s)=\sup_{B(f)>0}\mathcal C_s(f)/B(f).
\]
FI37–FI38 和第一根的变分式给
\[
   \Lambda_x\ \ge\
      \int_{I_\beta} [\,4/5-C\beta^{-1/2}-A_x(s)\,]_+\,ds .
 \tag{FI46}
\]
例如若在该窗固定正比例的部分上有 \(A_x(s)\le4/5-\eta_0\)，\(\eta_0>0\) 固定，则 FI34 左边趋于无穷。这个例子实际会排除该盒上一切有限物理能量的纵向非零根，比达到 32 强得多。FI34 也可直接用时间全段的 \(L_s\) 谱或 FI37 的两项差，无须这种过强上端。FI45 是真低根所需的抵消，FI46 还没有从原作用证明该抵消不足。

## 7　不用真空片也能比较谱

FI32、FI45 先用真空桥片，便于逐根写出不加误差的等式。现在将它们移回**一只实际的普通 \(r\) 步圆**。这里只需它的联合密度和原缝的读取规则。取 \(k=r-1\) 足够大，\(g=g_k\)，令 \(p_s=p_s^r\) 为真实桥片密度。用 FI31 的生成元换入 \(p_s\)，按同一标记集记其升序根为 \(\lambda_j^{[r]}(s;\mathcal M)\)，
\[
       \Lambda_j^{[r]}(\mathcal M)=
                       \int_0^1\lambda_j^{[r]}(s;\mathcal M)\,ds .
\]
本节有零标记时保留常数和首根。使用奇 \(k\) 也可以。FI16、FI17 的证明逐根适用，估计 \(E_k\le 2K_{\lfloor k/2\rfloor}/(e k)\) 无需半步的核正性。

### 7.1　同一切口的正上端

记 \(a_k=K_k/K_r,\ h=r_g=Tg/g\)，取 \(\Pi_{\mathcal M}\) 为标记集的谱投影。定义三个**与首根归一无关**的量
\[
 \begin{split}
 \alpha&=a_k\langle g,Tg\rangle-1,\\
 \delta_{\mathcal M}
   &=\frac{\operatorname{Tr}\Pi_{\mathcal M}T^k D_g}{2K_r}
     =\frac{\operatorname{Tr}\Pi_{\mathcal M}
                  (T^k h-T^{k+2}h^{-1})}{2K_r},\\
 \mathfrak X_k&=K_k^2/K_{2k}.
 \end{split}                                                     \tag{FI47}
\]
可把 \(T\) 换成未归一转移并同步改变 \(h,K_j\) 来计算这三项。特别 \(g^2\) 是 \(k\) 圆的单片边缘。若只知一只普通 \(r\) 圆的完整记录律，取其相邻片联合密度除已知的一步正核，便恢复相应的 \(k\) 步 Gauss 核至共同常数，再乘已知转移即可。此处对密度有完整性要求，不以有限频率的采样代替。令 \(\nu_s=H_{s,g}H_{1-s,g}/\lambda\)，其质量是 \(\langle g,Tg\rangle\)。有
\[
 p_s(z)\le a_k\nu_s(z),\qquad
 0\le\delta_{\mathcal M}\le\delta_{\rm all}
                    \le\alpha\le\frac{K_k-K_r}{K_r}\le E_k/K_r .
 \tag{FI48}
\]
第一项来自 \(T^k(X,Y)\le K_k g(X)g(Y)\) 的对角 Cauchy。积分给非负松量 \(\alpha\)。\(D_g\succeq0\) 给第一组比较。由 FI17 证明中未去掉的 \(\int g^2h\) 留在分母，
\[
     \operatorname{Tr}T^kD_g
        \le K_r[(1+\alpha)-(1+\alpha)^{-1}]
        \le 2K_r\alpha .
\]
\(\langle g,Tg\rangle\le1\) 给余下各式。

### 7.2　有限能窗的带热权比较

取 \(b>0\)，在 \(\mathcal M\) 内将所有 \(ke_i\le b\) 的根按原能量升序排列，共 \(m\) 根。令
\[
    \gamma_b=e^{-2b/k}-2 a_k e^b E_k.
\]
固定 \(b\) 和固定物理前缀时 \(\gamma_b\to1\)。在 \(\gamma_b>0\) 的格上，
\[
 \boxed{\quad
   \gamma_b\sum_{i=1}^m\rho_i^k\,\Lambda_i^{[r]}(\mathcal M)
                  \le 2\beta K_k\delta_{\mathcal M} .
       \quad}                                                     \tag{FI49}
\]
尤其右边不是各自的体积费用相减后再取绝对值。

证明取此能窗内单位 \(f\)。Cauchy 给
\(|f|,|Tf|\le e^{b/2}\sqrt{K_k}\,g\)，故正热核比值也满足 \(|u_{s,f}|\le e^{b/2}\sqrt{K_k}\)。由 FI48、FI5 和 \(\int g^2(h-1)_+\le E_k/K_k\)，
\[
 \begin{split}
 \int p_s |u_{s,f}|^2
   &\ge a_k\int\nu_s |u_{s,f}|^2-e^bK_k\alpha\\
   &\ge a_k\int |Tf|^2/h-e^bK_k\alpha\\
   &\ge a_k(e^{-2b/k}-e^b E_k)-e^bK_k\alpha
    \ge\gamma_b .
 \end{split}                                                     \tag{FI50}
\]
所以对任一前 \(j\le m\) 根，Gram 矩阵至少为 \(\gamma_b I\)。将同一批函数按真 \(p_s\) 正交化可知，未正交化的总平方梯度至少是前 \(j\) 个 \(\lambda_i^{[r]}\) 之和的 \(\gamma_b\) 倍。按递减权 \(\rho_i^k\) 作分部求和。另一方面 FI48、FI5 给
\[
  \sum_{i=1}^m\rho_i^k\int_0^1\!\int p_s|\nabla u_{s,f_i}|^2
    \le a_k\beta\operatorname{Tr}\Pi_{\mathcal M} T^k D_g .
\]
两式合并就是 FI49。未要求在真实 \(p_s^r\) 后左右独立。这里的 \(b\) 是格能量乘 \(k\) 的阈值，与立方首指数无关。

### 7.3　直接读普通热和与纵向标记

在每只固定物理盒上有普通热和的上端
\[
 \boxed{\displaystyle
 K_{\rm phys}(t)\le
 \liminf_{\rm orig} \sum_{i\ge1}
              \exp[-r\,\Lambda_i^{[r]}({\rm all})/(2\beta)] .}
 \tag{FI51}
\]
这里 \(r\) 个格步对应物理时长 \(t\)。再用 Jensen 也可改取真实 \(p_s^r\) 的 \(L_s\) 热和对 \(s\) 的积分。两项都是普通圈的单片观测判据。

取全谱，记 \(W_b=\sum_{ke_i\le b}\rho_i^k\)，\(E_k^b=\sum_{ke_i\le b} e_i\rho_i^k\)。对右侧实和的前 \(m\) 项用概率 \(\rho_i^k/W_b\) 的对数 Jensen，FI49 给
\[
 \log\sum_i e^{-r\Lambda_i^{[r]}/(2\beta)}
  \ge \log W_b+
    \frac{k E_k^b-rK_k\delta_{\rm all}/\gamma_b}{W_b}.
\]
此时 \(W_b\ge1,\ K_k\delta_{\rm all}\le a_k E_k\)，且 \(a_k\to1,\ k E_k=O(1)\)。所丢 \(K_k-W_b\) 与 \(k(E_k-E_k^b)\) 都至多 \(C e^{-b/4}K_{\lfloor k/2\rfloor}\)，直接逐根分出半个热时。先取原限序再令 \(b\to\infty\)，即得 FI51。这里用到了正物理时长的原热迹紧上端。FI51 可直接代替 FI33 中的全谱上端。

给 FI34 的同一批真实标记副本还可用
\[
 W_{\mathcal M}(t)=\liminf_{\rm 同表}\liminf_{\rm orig}
   \frac{2\beta\mathfrak X_k\,\delta_{\mathcal M}}
        {\Lambda_1^{[r]}(\mathcal M)},\qquad
    \sum_{i\in\mathcal M} e^{-tE_i}\ \le W_{\mathcal M}(t).
 \tag{FI52}
\]
这里 \(\mathcal M\) 要求标记向量非零，或其纵向分量非零。固定任一有限格，若标记空间非空，这个分母严格正。先固定任意一批有限能量的副本，在同表和原提取上取足够大的固定 \(b\) 使它们都在窗内。FI49 左端下控为最小根乘这批副本的 \(k\) 热和再乘 \(\gamma_b\)。用 \(\mathfrak X_k\ge K_k\)，过限并穷尽这些副本。若所有标记空间均空则按零处理。FI52 在参考盒给 \(A(Y/6)\) 上端。在目标有限纵长盒若
\[
              W_{\mathcal M_x}(t)\le e^{-32t/Y}                    \tag{FI53}
\]
就有 FI34 右端及 FI35。这样不用任何真空片密度，只需相邻片的完整普通联合密度、已知原电缝、整数平移和一组加权平方梯度的下界。计算最小根与连续密度的代价没有估计。

### 7.4　真实普通桥片上必须补足多少个方向

FI37–FI44 对真实 \(p_s^r\) 也逐式成立。FI41 只用了 §2.2 的端点梯度和单位群支撑。对每个固定物理能窗，FI49 给
\[
 \int_0^1 (m-n_\eta^{[r]}(s))_+\,ds
    \le \frac{2\beta K_k\delta_{\mathcal M}e^b}{\eta\gamma_b}
    \le \frac{2\beta a_k E_k e^b}{\eta\gamma_b}.                  \tag{FI54}
\]
这里 \(n_\eta^{[r]}\) 是标记内真实 \(p_s^r\) 的 \(L_s\) 根数，\(m\) 是同一标记内的物理原根窗计数。令 \(\eta=1/\beta\)，在 \(I_\beta\) 内归一后，右端是 \(O_b(\beta^4/k)\)，对固定前缀趋零。因缺失数为整数，除相对长度趋零的一份外，在该窗内**至少有 \(m\) 个方向**，去常数后全部满足 FI45。FI37 的跨边项现在完全由同一张普通原热圆的 FI2 后验计算。

还可让能窗随细化增长。固定任意 \(0<\zeta<1\)，取 \(b=\zeta\log k\)。仍有 \(\gamma_b\to1\)，FI54 在上述归一时间窗内的右端为 \(O(\beta^4 k^{\zeta-1})\)。因此在一只普通圆上，即使只看这很短一段桥片，若其跨边协方差在 FI45 的意义下只能支撑 \(d\) 维，且该上端覆盖相对长度有共同正下端的一批 \(s\)，则所有 \(ke_i\le\zeta\log k\) 的原根至多 \(d\) 个（若含常数再加一）。其余热和至多 \(e^{-b/2}K_{\lfloor k/2\rfloor}=o(1)\)。这给按真实场作维数检验的一条充分条件。

例如取所有标记，定义 \(d(s)\) 为满足
\[
   \mathcal C_s(f)\ \ge\ (4/5-\varepsilon)\,B(f)
    \quad\text{对该子空间内每个 }f
 \tag{FI55}
\]
的规不变、均值零子空间的最大维数，允许无穷，\(\varepsilon>0\) 固定。测试用 \(H^1(p_s^r)\)，形式连续，因为每个固定格 \(\Sigma_s\) 有界。若需只用可数个光滑测试保证可测性，可将 FI55 改用严格大于（零向量除外）并取全部有限组测试张成的上确界，FI45 的严格余量足够。对任一固定 \(0<\omega<1\)，用 \(d_\omega\) 表示使 \(d(s)\le d_\omega\) 的位置占 \(I_\beta\) 相对长度至少 \(\omega\) 的最小整数，允许无穷。于是
\[
             K_{\rm phys}(t)\le 1+\liminf_{\rm orig} d_\omega .
 \tag{FI56}
\]
上端一路没有乘体积。若 \(u_n(4,8,32)\) 上 \(t=u_n\) 的该值全尾有界，即得 S1。用立方的 FI33 后所述固定时长，若该下极限至多一，也已足够给严格初值。允许在 FI55 中额外要求 \(\|L_s f\|^2\le B(f)/\beta\) 并在算子域内测试，FI54 仍提供同一批方向。只给 FI55 时可能把大量高频方向计入，不能将 FI56 读作反向充分性。

## 8　把检验放到群本身，时间窗可取固定长度

这条路线只用于能量比较。原作用、完整转移幂、圆上的原场联合律均保持不变。改变的是从原缝读取一张片的随机规则。得到的空间是紧的 \((SU(2))^q\)，对每个桥位置都有精确的 \(4/5\) 项。最后所需的是一族只有有限个接近一的正特征值的紧算子。

### 8.1　逐端点抽取一段群热核

这里改将单边电核相对于 Haar 归一，记
\[
 K(X_e,Y_e)=\frac{\exp(\beta X_e\cdot Y_e)}
                        {\int\exp(\beta X_e\cdot y)dy}.
\]
\(T=M K^{\otimes q}M\Pi/\lambda_G\) 中同步改变首根 \(\lambda_G\)，所得 \(T\) 恰为 FI1 的同一个。令 \(\Delta_G\) 为半径一的三球上的 Laplace，特征值 \(-n(n+2)\)。给任意 \(R_0>1\)，设
\[
    h_0=(2\beta R_0^2)^{-1},\qquad
    \epsilon=8q \exp[-\beta(R_0-1)^2/2].
\]
存在一个非负中心卷积次概率核 \(R\)，使
\[
 \tilde K=e^{h_0\Delta_G}R,\qquad
       0\le K-\tilde K\le (\epsilon/q)K .                         \tag{FI57}
\]
不等式逐端点成立。固定物理前缀，\(q=O(a_{\rm tab}^{-3})\)，
\(\beta\sim c_G\log(1/a_{\rm tab}),\ c_G>0\)。按需要预先选大而固定的 \(R_0\) 就能使 \(\epsilon=o(a_{\rm tab}^P)\)，本文取 \(P>4\)。这是每缝全体边的上端。\(h_0\) 仍是 \(1/\beta\) 的固定倍数。

下面给直接证明，亦可对照 [#64 ELECTRIC A1](../../2026-12-12/innovations64/ELECTRIC.md) 的群热混合。令四维标准布朗运动从 \(X_e\) 出发，时长 \(d=1/\beta\)，记径向过程为 \(r_t\)。只条件于末半径为一时，末角密度为 \(K\)。给定径向整路，末角分布为从 \(X_e\) 出发的球热核，时长
\[
                 \tau=\int_0^d \frac{dt}{2r_t^2}.
\]
确实可先独立取一条四维布朗半径和生成元为 \(\Delta_G\) 的球布朗运动，再让后者按上述时钟走。半径生成元为 \((\partial_r^2+3r^{-1}\partial_r)/2\)，由极坐标 Laplace 公式，此乘积过程的笛卡儿生成元恰为 \(\Delta_{\mathbb R^4}/2\)。径向不碰零可由停住的 \(r^{-2}\) 鞅得到。条件末半径为一可先用薄球壳，按末点分解成普通高斯桥后取极限。对有界连续的径向路测试和末角测试，这两侧连续性由桥表示和有界收敛给出，桥也几乎必然不碰零，因它在任何严格短于 \(d\) 的前段对原布朗运动绝对连续。再按测度等式推广到有界可测测试。

混合中只保留 \(\tau\ge h_0\)，把 \(\tau-h_0\) 对应的热核按原权相加就是 \(R\)。若 \(\tau<h_0\)，则路径某处半径超过 \(R_0\)。再给定两个单位端点，整条高斯桥是直线段加 \(\beta^{-1/2}\) 倍的标准四维布朗桥。直线段不离开单位球。故至少一坐标的标准桥绝对值曾超过 \(\sqrt\beta(R_0-1)/2\)。一维标准桥的单侧上穿概率为 \(e^{-2u^2}\)，由在高度 \(u\) 反射终段后，终点 \(2u\) 与零点的正态密度之比即得。两侧四坐标求和给 FI57。先由此得几乎处处的密度比较，再由 \(h_0>0\) 下的连续性推广到处处。

记 \(\tilde T=M\tilde K^{\otimes q}M\Pi/\lambda_G\)。对充分细格，逐点有
\[
 (1-\epsilon)T\le\tilde T\le T,\qquad
       |(T-\tilde T)f|\le\epsilon T|f|,\qquad
       \|T-\tilde T\|\le\epsilon .                               \tag{FI58}
\]
第一式是核比较，后两式由正核给出。没有用反向群热方程，也不主张 \(K\) 可整份抽出固定正热时。

### 8.2　真实热圆的群值读数

在 \(0<s<1\) 记
\[
  P_s=(e^{s h_0\Delta_G})^{\otimes q},\qquad
  Q_s=(e^{(1-s)h_0\Delta_G}R)^{\otimes q}.
\]
给定 FI2 的原缝两端 \(X,Y\)，改用
\[
      \Pr(Z\in dz\mid X,Y)
       =\frac{P_s(X,z)Q_s(z,Y)}{\tilde K^{\otimes q}(X,Y)}\,dz .
 \tag{FI59}
\]
这是逐边独立的正规化读数。所有真实原缝都参与读取。设 \(p_s^{G,r}\) 为 \(r\) 步普通原圆的群读数密度，\(L_s^{G,r}\) 为 FI31 左式在乘积三球上的相应算子。光滑正密度保证固定格上离散谱，仍取规不变的函数，保留指定平移和中心标记。记
\(\Lambda_i^{G,r}(\mathcal M)=\int_0^1\lambda_i^{G,r}(s;\mathcal M)ds\)，含常数时从常数数起。

仍取 FI47 的 \(k=r-1,\ g=g_k,\ a_k,\delta_{\mathcal M}\)，用原转移及原圆计算。写
\[
 H_f=P_s(Mf),\quad W=Q_s(Mg),\quad u_f=H_f/H_g,\quad
 \nu_s=H_g W/\lambda_G,\qquad
 \widetilde\gamma_b=\gamma_b-4\epsilon a_k e^bK_k .
\]
对 \(\epsilon\le1/2,\ \widetilde\gamma_b>0\) 以及 FI49 同一能窗，
\[
 \boxed{\displaystyle
   \widetilde\gamma_b\,h_0
       \sum_{i=1}^m\rho_i^k\Lambda_i^{G,r}(\mathcal M)
       \ \le\ \frac{K_k}{1-\epsilon}
                  (\delta_{\mathcal M}+\epsilon a_k).}             \tag{FI60}
\]
这是普通原热圆的比较。推导中不需要改变热圆长度或作用。

先用 FI59 的分母与真实电核之比，连同 FI48 的对角 Cauchy，得到
\[
   p_s^{G,r}\le \frac{a_k}{1-\epsilon}\nu_s,\qquad
   \int \left(\frac{a_k}{1-\epsilon}\nu_s-p_s^{G,r}\right)
            \le \frac{\alpha+\epsilon}{1-\epsilon}.
\]
对 \(C_s(f)=\int\nu_s |u_f|^2\)，热方程及剩余正核的 Cauchy 给出
\[
 \begin{split}
 -C_s'(f)&=2h_0\int\nu_s|\nabla u_f|^2,\\
 C_0(f)&=\int (\tilde T g/g)|f|^2\le \int r_g |f|^2,\\
 C_1(f)&\ge\int |\tilde T f|^2g/(\tilde T g)
                       \ge\int |\tilde T f|^2/r_g .
 \end{split}                                                       \tag{FI61}
\]
末端先把 \(R^{\otimes q}\) 从 \(W\) 移到 \(|H_f|^2/H_g\) 再作 Cauchy。对窗内单位 \(f\)，用 FI50 前的逐点界以及 FI58 得
\[
  C_s(f)\ge \int |Tf|^2/r_g-2\epsilon e^bK_k
           \ge e^{-2b/k}-e^b E_k-2\epsilon e^bK_k.
\]
第一步用 \(|Tf|,|\tilde T f|\le e^{b/2}\sqrt{K_k}\,Tg\) 和
\(\int (Tg)^2/r_g=\langle g,Tg\rangle\le1\)。于是
\(\int p_s^{G,r}|u_f|^2\ge\widetilde\gamma_b/(1-\epsilon)
\ge\widetilde\gamma_b\)。这里用 \(K_k\ge1,\ a_k\ge1\) 及 FI50。

对整窗求和时不乘窗维数。原场每一点处的向量 \((\rho_i^{k/2} f_i)_i\) 范数至多 \(\sqrt{K_k}g\)。把 FI58 及上段的平方差估计作向量版，得
\[
 \sum_{i=1}^m \rho_i^k\,(C_0(f_i)-C_1(f_i))
       \le 2K_r\delta_{\mathcal M}+2\epsilon K_k .
\]
以 \(p_s^{G,r}\) 正交化，再按 FI49 的递减热权分部求和，得 FI60。固定原前缀有 \(a_k\to1,\ k\epsilon\to0\)。因此 FI51、FI52 分别给出
\[
 \begin{split}
 K_{\rm phys}(t)&\le\liminf_{\rm orig}
                 \sum_i e^{-r h_0\Lambda_i^{G,r}({\rm all})},\\
 \sum_{i\in\mathcal M}e^{-t E_i}
    &\le\liminf_{\rm 同表}\liminf_{\rm orig}
       \frac{\mathfrak X_k(\delta_{\mathcal M}+2\epsilon)}
             {h_0\Lambda_1^{G,r}(\mathcal M)} .
 \end{split}                                                       \tag{FI62}
\]
第二行沿用 FI52 的非零标记。第一行的 Jensen 证明中多出的项至多 \(O(r\epsilon K_k)=o(1)\)。

### 8.3　真正需要的跨边项只有接近完全抵消的部分

在 \(p=p_s^{G,r}\) 上，梯度用 \(\delta Z_e=a Z_e\) 的正交架表示，\(a\) 遍历三根虚单位。用 FI59 左右单边核的对数梯度
\[
   S_e=\nabla_{z_e}\log[P_s(X,z)Q_s(z,Y)],\qquad
   \Gamma_{eh}=\operatorname{Cov}(S_e,S_h\mid Z=z),\quad e\ne h .
\]
条件分布就是实际原圆加 FI59 的联合律。分母与 \(z\) 无关，故
\(\nabla_e\nabla_h\log p=\Gamma_{eh}\)，按行列取对应次序。记
\[
 \begin{split}
 B(f)&=E_p|\nabla f|^2,\qquad A_e=-p^{-1}\operatorname{div}_e(p\nabla_e),\\
 \mathcal C(f)&=\sum_{e\ne h}\operatorname{Re}E_p
                   \langle\nabla_e f,\Gamma_{eh}\nabla_h f\rangle,\\
 \mathcal H(f)&=\sum_e\|A_e f\|_p^2+
            \sum_{e\ne h}E_p\|\nabla_h\nabla_e f\|_{\rm HS}^2 .
 \end{split}
\]
则每个 \(0<s<1\) 上有
\[
 \boxed{\qquad \|L_s^{G,r} f\|_p^2=\mathcal H(f)-\mathcal C(f),
            \qquad\mathcal H(f)\ge(4/5)B(f).\qquad}               \tag{FI63}
\]
第一式交叉项只对不同边分部两次，没有对同一边的协变导数作交换。第二式由 FI39 直接给出。现在 \(b_e\) 变为李代数值，保持 \(Z_e\) 的两端规变作用为 \([a,b_e]\)。十根旁边的长度平方和恒为十。因而没有径向分量、尾概率或 \(o(1)\) 的损失。式中正负项均取真实热圆下的期望。

在所需标记内除去常数，取 \(H^2\) 的规不变函数，以 \(\mathcal H\) 为平方范数。由 FI63，\(\mathcal C\) 是紧自伴型，其正特征值记为
\[
  1>\xi_1(s)\ge\xi_2(s)\ge\cdots>0,
\]
不足处补零。这里对 \(\mathcal H\) 取相对特征值，即求
\(\mathcal C(f,v)=\xi\mathcal H(f,v)\) 对所有测试 \(v\) 成立的非零 \(f\)。确实在固定格和 \(s\) 上，\(\Gamma\) 有界，\(|\mathcal C|\le C B\)。由 FI63 及去常数的 Poincaré 不等式，\(\mathcal H\) 控制 \(L_s^{G,r}\) 的图范数。图范数等价于通常 \(H^2\)，可在群 Laplace 的特征标矩阵元基内先证无漂移的情形，再吸收有界一阶项。反向控制由定义直接成立。\(H^2\) 到 \(H^1\) 的嵌入紧。等于一会使 \(L_s^{G,r}f=0\)，故不能发生。固定格、闭内区间上这些界一致，可按加常数的商空间工作。以有限维群多项式子空间逼近可见每个 \(\xi_j\) 可测，且高于任一固定正数的根数有共同有限上端。

把去常数的 \(L_s^{G,r}\) 根记为 \(\lambda_j^+(s)\)。有
\[
        \lambda_j^+(s)\ \ge\ \frac45(1-\xi_j(s)).                 \tag{FI64}
\]
取前 \(j\) 根的线性组合，使它与 \(\mathcal C\) 的前 \(j-1\) 个正方向按 \(\mathcal H\) 正交，若正根更少则全正交。该函数一方面满足 \(\|L_s^{G,r} f\|^2\le\lambda_j^+ B(f)\)，另一方面由 FI63 至少为 \((1-\xi_j)\mathcal H(f)\)。这给 FI64。

取任意固定闭内区间 \(I\subset (0,1)\)，长度 \(|I|>0\)，记 \(\bar\xi_j=|I|^{-1}\int_I\xi_j(s)ds\)，\(c_I=4|I|/5\)。只需**有限个**正根的热和
\[
 \boxed{\displaystyle
  K_{\rm phys}(t)\le 1+\liminf_{\rm orig}
    \sum_{\bar\xi_j>1/2}
            \exp[-r h_0 c_I(1-\bar\xi_j)] .}                      \tag{FI65}
\]
此式取所有标记。先在 FI60 及 FI51 的对数 Jensen 证明中保留固定 \(b\) 的窗。用 FI64 替代每个非常数方向。满足 \(\bar\xi_j\le1/2\) 的部分至多 \(e^bK_k e^{-r h_0 c_I/2}=o(1)\)。其余用 FI65 求和，先过原限序再取 \(b\to\infty\)。这里不能把所有补零后的指数都相加。右侧也可换成 \(I\) 上按 \(s\) 逐个算 \(\xi_j(s)>1/2\) 的相应热和再平均。证明对前 \(m\) 项的指数用 Jensen，再把每个 \(s\) 处舍去部分的同一误差计入即可。

对 FI52 的非零标记，FI62 右侧第二行中
\(\Lambda_1^{G,r}\) 可以换成 \(c_I(1-\bar\xi_1)\)。尤其只需同表给出
\[
 \liminf_{\rm 同表}\liminf_{\rm orig}
    \frac{\mathfrak X_k(\delta_{\mathcal M_x}+2\epsilon)}
          {h_0 c_I(1-\bar\xi_1)}
           \le e^{-32t/Y}                                       \tag{FI66}
\]
及 FI34 中参考盒的 \(F\) 和其余输入，便有 FI35。相反，每批固定物理能量的 \(m\) 个非常数方向，都强迫
\[
    \sum_{j=1}^m\int_I (1-\xi_j(s))ds=O_{\rm 前缀,m,b}(\beta/k).
                                                                    \tag{FI67}
\]
由 FI60 对覆盖该批的固定能窗和 FI64 即得。这里的 \(m\) 是删去一份首根后的原根数，允许有额外的能量趋零副本。右端随 \(\beta\) 指数小，故若某个所需方向在长度有共同正下端的部分上满足 \(1-\xi_j(s)\ge c\beta^{-D}\)，其中 \(c>0,D<\infty\) 固定，就不能支撑这样的原低能窗。FI65 使用的是接近一的程度和重数。FI63 仍容许这样的跨边项，单从每根边的交换子不能估计 FI66。

## 9　固定片区的整个局部算子代数

本节是独立的真实原格结论。保留 \(K_{k/2}=O(1)\) 的固定物理热迹上端、原运行斜率及 [第 69 轮的有限模板输入](../../2026-12-12/variance69/CASIMIR.md)。梯度估计用到 \(\beta^2/k=O(\beta)\)。它不用 FI60 的截取，也不用任何长距离的自由场代换。以下固定物理前缀，\(k\asymp a_{\rm tab}^{-1}\) 是一段正物理时间的偶数格步，\(b<\infty\) 固定，\(P_b=\mathbf1_{\{ke_i\le b\}}\)。原热迹紧上端给 \(\operatorname{rank}P_b\le e^bK_k=O_b(1)\)。局部算子作用在原空间片各根边的 \(L^2(SU(2))\) 张量积上，然后在两端压回 Gauss 空间。允许其只在该片区有支撑、范数至多一，随格距和所选低态任意变化。它可以是一个与场值乘法不对易的投影。

令 \(S\) 是任意固定有限批空间片边，允许位置随格距改变。记
\(\omega_0(A)=\langle\psi,A\psi\rangle\)。有
\[
 \boxed{\displaystyle
   \sup_{\|A\|\le1,\,{\rm supp}(A)\subset S}
       \|P_b(A-\omega_0(A)I)P_b\|=o(1).}                         \tag{FI68}
\]
对 \(|S|\le m\) 的一切选择一致，\(m\) 可取任一预定有限整数。重根和任意近的异根可以共同取任意线性组合。证明还给出一个具体的局部极限密度算子。它的变量与动量两份协方差都从原四维固定模板投影读出。

### 9.1　先取一只有限空间块的树坐标

在三维空间片上固定一只有内外余量的有限立方块。以一棵生成树和一个根将树边置一，保留全部 \(m_0\) 个非树边。其变量 \(H_l\) 是相应的基回路，搬回同根。把块内的顶点规变同时施于出块的边，就可将原 Haar 变量一一改写为树的顶点标架、\(H_l\) 和块外的其余边。Haar 测度仍是乘积，规不变函数与标架无关。取
\[
       A_l=\sqrt\beta\,\log H_l\in\mathbb R^3,\qquad
       |A_l|<\pi\sqrt\beta,\qquad d=3m_0 .
\]
取主对数，负单位点为零测集。把非树边部分乘 Haar Jacobian \(j_\beta(A)\) 的平方根，再延零到 \(L^2(\mathbb R^d)\)，其中
\[
 j_\beta(A)=
   \prod_l\frac{1}{2\pi^2\beta^{3/2}}
          \left(\frac{\sin(|A_l|/\sqrt\beta)}
                     {|A_l|/\sqrt\beta}\right)^2 .
\]
记如此得到的 \(f\) 的非树部分约化密度算子为 \(\sigma_f\)。其余变量全部取偏迹。

在无限四维单位格上令 \(\mathbb P\) 为二形式到
\(\overline{\operatorname{im}d_1}\) 的正交投影，逐色独立。\(G\) 为这一协方差的中心高斯曲率，只用有限个坐标。令 \(L\) 把各基回路选定的一张有向空间填充面求和，所有面在时间零层。\(D\) 将实向量 \(\tau\in\mathbb R^d\) 放在这 \(m_0\) 根非树边上，其余四维边置零，再取 \(d_1\)。故 \(LD=I,\ \mathbb P D=D\)。令 \(W\) 在与零层相邻的未来电面上为一，零层磁面上为一半，在过去电面上为零，其余面可置零。定义
\[
 \begin{split}
 C&=L\mathbb P L^*,\qquad Q=D^*W D,\qquad
 V_+=D^*W\mathbb P W D,\qquad \Xi=Q-V_+,\\
 G_C(a)&=(2\pi)^{-d/2}(\det C)^{-1/2}
                          \exp(-a^*C^{-1}a/2),\\
 \sigma_*(a,a')&=G_C((a+a')/2)\exp[-(a'-a)^*\Xi(a'-a)/2] .
 \end{split}                                                       \tag{FI69}
\]
\(C>0\) 由 \(L\mathbb P D=I\) 给出。填充面的选择不影响协方差，因为闭差在一切 \(d_1\) 像上取零。时间反射给
\[
             L\mathbb P W D=I/2 .
\]
事实上反射固定 \(L,D\) 的空间源，并把 \(WD\) 变为 \((1-W)D\)。还可直接验
\(\Xi=D^*W(I-\mathbb P)W D+D^*(W-W^2)D\succeq0\)。

要证明的是
\[
 \boxed{\displaystyle
       \sup_{f\in P_b,\,\|f\|=1}\|\sigma_f-\sigma_*\|_1
                \longrightarrow0 .}                             \tag{FI70}
\]
这里及下文 \(f\in P_b\) 表示属于投影像。允许固定有限批互距趋无穷的树块，规变分别取根，极限取各块 FI69 的张量积。

### 9.2　所用固定模板输入和紧性

采用 [#128 B22、B27](../physical-probe128/README.md) 所用的原四维固定模板高斯矩极限和其低能压缩。具体所需如下。

* 固定有限批短路搬运到同根的 \(\sqrt\beta\,\operatorname{Im}P\) 在普通圆上趋 \(G\)，联合矩收敛。互距趋于无穷的固定批模板有独立极限。对每个固定 \(0<\eta<1\) 有 \(E e^{\eta\beta(1-\operatorname{Re}P)}=O_\eta(1)\)。任意固定回路是有限个搬运面之积，故其主对数乘 \(\sqrt\beta\) 也有一致高斯型尾界。可用群距离的三角不等式以及 \(\theta^2\le(\pi^2/2)(1-\cos\theta)\)。
* 对固定宽度 \(r_0\) 的规不变插入 \(H_\beta\)，若自身及任意有限批远移有二阶联合矩收敛，异地乘积趋均值乘积，记均值极限为 \(h\)，则 \(\|P_b(T_{H_\beta}-hT^{r_0})P_b\|\to0\)。这里的插入含完整 \(r_0\) 步热权。确实在 \(k/2\) 长的臂内将减均值插入对称平均到 \(N\) 个互距趋无穷的位置。其 \(i,j\) 元的平均幂系数至少为 \((\rho_i\rho_j)^{(k/2-r_0)/2}\)。核内 Cauchy 给 Hilbert–Schmidt 范数平方至多 \(K_k\) 乘这一平均读数的二阶矩。先过原限序再送 \(N\to\infty\) 即得。允许复值读数。
* 对每根固定边 \(e\)，有 \(\sup_{f\in P_b,\|f\|=1}\|\nabla_e f\|^2=O_b(\beta)\)。除 B27 外，这个较弱的阶数也可直接查。写 \(f=T\tilde f\)，则 \(|\tilde f|\le e^{b/k+b/2}\sqrt{K_k}g_k\)。对 \(T\) 左端求导，只出现该边周围半份磁面和一个电面的对数导数 \(D_e\)，满足 \(|D_e|^2\le C\beta^2\sum(1-\operatorname{Re}P)\)。Cauchy 后，\(\|\nabla_e f\|^2\) 至多常数倍
\(K_k\int g_k(X_-)T(X_-,X)T(X,X_+)g_k(X_+)|D_e|^2\)，电面在导数那一步，保留其时间键。把 \(K_kg_k(X_-)g_k(X_+)\) 换成 \(T^k(X_+,X_-)\) 只减去正测度，总质量至多 \(K_k-K_{k+2}=O_b(k^{-1})\)，因为去读数后第一项至多 \(K_k\)。被减部分用 \(C\beta^2\)，普通圆部分用上项的指数矩，共给 \(O_b(\beta)\)。

第一项对缩放的基回路给 \(A\Rightarrow LG\)。例如只要在所有有关面靠近单位时把乘积和对数展开至一次，余项的任意固定矩趋零。第二项用于 \(|A|^2\)，给 \(\sup_f\operatorname{Tr}(|A|^2\sigma_f)=O_b(1)\)。也可以由 \(|f|^2\le e^bK_k g_k^2\) 得到。

非树边的偏导只改这一根原边，规变标架是等距的。对任一固定半径球，在 \(A\) 坐标里导数的 \(L^2\) 范数平方由第三项除以 \(\beta\) 及 Jacobian 的有界对数导数控制。于是 \(\{\sigma_f\}\) 在迹范数下预紧。具体地，先在大球内光滑截断，外部总平方质量用二次矩界。再在固定更大立方块内作 Fourier 截断，余项用平方梯度除以截断频率平方。这两步可使每个态在同一个有限秩投影外的质量小于任给 \(\delta\)。部分迹的迹范数误差至多 \(2\sqrt\delta\)，从纯态的外积分解和 Cauchy 即见。此论证不要求极坐标的导数在负单位处一致有界。

### 9.3　非对角密度也由四维模板确定

取 \(L^2(\mathbb R^d)\) 上光滑紧支的核 \(J(a,a')\)。将它压回非树坐标，作用为
\[
      f(X)\ \longmapsto\
           \int J(A,a')\sqrt{j_\beta(a')/j_\beta(A)}
                              f(X(a'))\,da' .
\]
\(X(a')\) 是把指定非树变量改为 \(\exp(a_l'/\sqrt\beta)\) 而保持其余坐标不变的片。在每个树块上可先对根的共同共轭平均 \(J\)。这不改变任意规不变态中的期望，因为根部的规变也等距地改变被迹掉的变量。FI69 在同一共轭下不变。

对窗内单位 \(f\)，把两侧的 \(f\) 换成 \(Tf\) 仅有 \(O_J(b/k)\) 的误差。将 \(\langle Tf,J Tf\rangle\) 展开成两实步路径积分。保持过去的一步不动，只在未来一步把 \(X\) 换为 \(X(a')\)。这恰是原两步之内插入
\[
   H_\beta=\int J(A,a')\sqrt{j_\beta(a')/j_\beta(A)}
                     \exp[-\beta \Delta S_+(A,a')]\,da',
 \quad
   \Delta S_+=\tfrac12\Delta V+\Delta V_{\rm el,+}.               \tag{FI71}
\]
其中 \(\Delta\) 表示替换后的面价减原价。时间键仍在原积分中，电面取未来的那一层。核已在根部作平均，故插入规不变，且只占固定模板。\(J\) 的紧支保证每份改动至多 \(C_J/\sqrt\beta\)。一阶导数由所改面的虚部控制，二阶导数有一致上端，从而
\[
 |\beta\Delta S_+|\le
       C_J\big(1+\sum_{P\text{ 被改}}\sqrt\beta|\operatorname{Im}P|\big).
\]
FI71 的任一固定次矩及有限批远移的乘积均一致可积，由前述指数矩和 Hölder 即得。没有以 \(\exp(C\beta)\) 作为可积上端。

在固定模板极限中，令 \(a=LG,\ \tau=a'-a\)。改动使被改曲率的一次项由 \(G\) 变成 \(G+D\tau\)。这是在同根标架中展开有限个群乘积，各条不同短搬运之间的差是趋于单位的固定回路。面价的二次项为曲率平方的一半。因此
\[
 \beta\Delta S_+\ \Rightarrow\
        \tau^*D^*W G+\tfrac12\tau^*Q\tau .                        \tag{FI72}
\]
同一展开在 \(J\) 的支撑上对 \(a'\) 一致。取固定模板压缩后，FI71 的期望趋于
\[
 \int da\,da'\,J(a,a')G_C(a)\,
    E\!\left[e^{-\tau^*D^*WG-\tau^*Q\tau/2}\mid LG=a\right].
\]
条件高斯 \(D^*WG\) 的均值和协方差分别为 \(C^{-1}a/2\) 和 \(V_+-C^{-1}/4\)。配平方所得正是
\[
                  \int J(a,a')\,\sigma_*(a',a)\,da\,da'.
\]
一半磁面、整份未来电面的选择决定 FI69 的动量因子。上式对每个光滑紧支核成立，故由预紧性所有迹范数极限都是 FI69，亦证明该核为正且迹一。若取多个远离的树块，固定模板输入给相同推导中的独立高斯族。它们的 \(C,Q,V_+\) 分块对角。由此得到 FI70 及其张量积版本。这里的 \(\sigma_*\) 只描述固定格点数下的局部态。

### 9.4　回到原边和整块热权

任一固定批互相相距有界的原边可放在有限三维块的内层。选择树时，先在外边界上连成一棵树，根取边界顶点，再向内扩展。于是界面标架的所有路径均避开被测原边。原边上的任意算子经坐标变换后只作用于块内树标架和非树变量上，不改变出块及其余变量。因为外部坐标的变换只用边界标架，它与被测原边的操作对易。夹住归一常数树函数，就得到非树变量上的一个算子，范数不增。多块的变换分别进行，允许最终算子跨块纠缠。FI70 及迹范数对偶给窗内任一两单位态期望之差为 \(o(1)\)，且对所有这些收缩一致。对角元的极化给 FI68。固定 \(m\) 而位置任意时，若不一致，取违例子列使每对相对向量固定或相距趋无穷。前者并块，后者用张量积版本，即得矛盾。周期穿边可先平移回一只固定块。

还有两个直接结果。其一，按固定物理前缀有
\[
 \sup_{|S|\le m,\ \|A\|\le1}
 \left\|T^{k/2}(A-\omega_0(A)I)T^{k/2}\right\|_1
           \longrightarrow0,\qquad {\rm supp}(A)\subset S .      \tag{FI73}
\]
省略了两端 Gauss 投影。先在窗内由 FI68 乘 \(K_k\)，再对带一条窗外腿的项按两边 Hilbert–Schmidt 范数 Cauchy，窗外平方和至多 \(e^{-b/2}K_{k/2}\)。先过原限序再令 \(b\to\infty\)。其二，允许另带任意辅助系统。若联合态在原片一侧支撑于 \(P_b\)，读出 \(S\) 和辅助系统所得的密度，在迹范数中趋于该片首态的 \(S\) 边缘与原辅助系统边缘的乘积，对联合态一致。取窗内正交基，用 FI68 对每个矩阵元作偏迹的迹范数对偶，再将辅助系统的矩阵块求和。块总迹范数不超过 \(\operatorname{rank}P_b\)，由正性及两个对角质量的几何平均即得。

故在同一固定物理盒，任何靠固定根数的边上任意尖锐量测来区别低能共振、或在这些边上做任意有界非对角操作来产生非标量低能矩阵元的分支都被排除。可按对角选出某个无显式速度的 \(m(a_{\rm tab})\to\infty\) 保持 FI68 与 FI73。这个选择不提供物理尺度的半径，也不给在每根边求和再乘四维格点数后仍小的速度。精确的局部压缩和红外的带符号热权差之间还留有这一步。

### 9.5　原电、磁多项式的余项一起控制

FI68 还可以带上任意固定次的原边微分和面价权。对固定 \(S\) 及其中的空间方格定义正算子
\[
    Z_\beta=1+\beta^{-1}\sum_{e\in S}(-\Delta_e)
                 +\beta\sum_{p\subset S}(1-\operatorname{Re}P_p).
\]
它作用在原边上，外面张量恒等。对任意固定非负整数 \(d_0\)，凡
\[
 \qquad A=Z_\beta^{d_0} C_0 Z_\beta^{d_0},\qquad
   \|C_0\|\le1,\quad {\rm supp}(C_0)\subset S ,                 \tag{FI74}
\]
按二次型读取，FI68、FI73 仍在这样整个集合上一致成立。原电 Casimir 除以 \(\beta\) 或原磁面价乘 \(\beta\) 都是 \(0\) 到 \(Z_\beta\) 之间的型。任意固定次数先作此归一，再取矩的余项也可按下述证明直接控制。

关键是对 \(j=k,k/2\) 及任意预定整数 \(l\ge1\)，
\[
       \|Z_\beta^l T^{j/2}\|_{\rm HS}^2
              =\operatorname{Tr}(Z_\beta^l T^j Z_\beta^l)
              =O_{l,S}(1).                                      \tag{FI75}
\]
半幂在谱上定义。把中间 \(T^j\) 写成一实步、\(T^{j-2}\)、一实步。从两端求导，再在同一片处取迹。每个 \(Z_\beta^l\) 作用在一步正核上，除去该步核后，所得读数的绝对值至多是固定次数、固定系数上端的多项式，变量为局部
\[
          \sqrt\beta|\operatorname{Im}P|,\qquad
                         \beta(1-\operatorname{Re}P).
\]
这里逐个时间键先算后平均。确实一次导数先除 \(\sqrt\beta\)，落在对数热权或归一面价上给第一个变量，二次及以上重复这种导数给有界量。一般项由乘积法则得到。因而真实 \(j\) 步普通圆的指数矩与 \(K_j=O(1)\) 证明 FI75。这也直接适用于有限次有序乘积及其伴随。没有对无限维的无界算子作循环换位，可先用光滑核求两端导数。

由 FI75 有
\[
 \sup_{f\in P_b,\ \|f\|=1}\|Z_\beta^l f\|^2=O_{b,l,S}(1),
 \quad
 \|Z_\beta^l(I-P_b)T^{k/2}\|_{\rm HS}^2
                  \le e^{-b/2}\|Z_\beta^lT^{k/4}\|_{\rm HS}^2 .
 \tag{FI76}
\]
首式用 \(P_b\preceq e^b T^k\)。把 FI74 两侧的 \(Z_\beta^{d_0}\) 都截在 \(Z_\beta\le R\)，窗内原来每条腿的向量误差由 \(l=d_0+1\) 控到 \(O_b(R^{-1})\)。截后是范数至多 \(R^{2d_0}\) 的局部算子，按 FI68 先固定 \(R\) 取原限序，再送 \(R\to\infty\)。热权版用 FI76 的第二项支付窗外腿，即得 FI73 的扩展。

若直接取固定次有序乘积 \(B\)，由上述两端导数论证，对任意固定 \(l\) 也有 \(\|(B^*B)^l T^{j/2}\|_{\rm HS}=O(1)\)。以 \(B\) 的奇异值截断即可得同样的低能和热权结论。具体地先取作用在光滑函数上的微分算子之闭包，光滑函数也在形式伴随的域中，任意固定次迭代在其上等于微分式。截后和截差仍只作用在原 \(S\) 上。这样既容许先用某个局部投影选择高表示，也对归一后任意固定次矩的高表示余项给出一致可积性。此处截断参数仍须先固定。

## 10　有限表示次数的普通圆判据

FI68 针对固定根数的边。本节允许同时用全片所有的边，给出**每边表示次数只需 \(O(\beta)\)** 的变分检验。此处只截分子，保留从同一普通圆算出的共同正分母。结论沿用 FI60 的真实群读数 \(p_s^{G,r}\)，不需要知道低能本征函数或真空片。

取固定 \(P>4\)，在 FI57 选 \(R_0\) 使 \(\epsilon=o(k^{-P})\)。设
\[
 \eta=k^{-2(P+4)},\quad
 N=\left\lceil 4e\beta+\log_2(2q/\eta^2)\right\rceil,\quad
 g^\sharp=g+\eta\,\frac{Tg}{\langle g,Tg\rangle},\qquad g=g_k .
 \tag{FI77}
\]
这里 \(e\) 是自然对数的底。\(g^\sharp\) 与首根归一无关。记 \(\mathcal P_{5N}\) 为每条边上取至多 \(5N\) 次四元数坐标多项式的全片张量积。在群上它就是各边取维数至多 \(5N+1\) 的不可约表示的矩阵元所张成的空间。令
\[
 \mathcal V_s=\operatorname{span}\left\{1,\
              \frac{F}{P_s(Mg^\sharp)}:\ F\in\mathcal P_{5N}\right\}.
\]
按规不变及标记投影限制此空间。用 \(p_s^{G,r}\) 算质量矩阵和平方梯度矩阵，依次记广义根为 \(\lambda_j^N(s;\mathcal M)\)，再记 \(\Lambda_j^N=\int_0^1\lambda_j^N ds\)。只计实际维数，去掉线性相关列。对 \(0<s<1\)，\(P_s\) 在每一个有限表示内为非零标量，故分母是否属于多项式空间与 \(s\) 无关。包含常数的全谱从零根起。给每个固定 \(b\)，有
\[
 \boxed{\displaystyle
 (1-o(1))\,h_0\sum_{i=1}^m \rho_i^k\,\Lambda_i^N(\mathcal M)
       \le \frac{K_k}{1-\epsilon}
                (\delta_{\mathcal M}+\epsilon a_k)+o(k^{-P}) .}    \tag{FI78}
\]
\(m\) 仍是 FI60 的真窗维数。给定这只普通圆与原一步，左边所用的有限矩阵的定义不含 \(m,b\)。在同一限序下得到
\[
 \begin{split}
 K_{\rm phys}(t)&\le\liminf_{\rm orig}
               \sum_{i=1}^{\dim\mathcal V_s^{\rm Gauss}}
                     e^{-r h_0\Lambda_i^N({\rm all})},\\
 \sum_{i\in\mathcal M}e^{-tE_i}
    &\le\liminf_{\rm 同表}\liminf_{\rm orig}
       \frac{\mathfrak X_k(\delta_{\mathcal M}+ k^{-P})}
                           {h_0\Lambda_1^N(\mathcal M)} .
 \end{split}                                                       \tag{FI79}
\]
第二行限非零标记，若空间空，按零处置。上端分别接 FI33 的 S1 判据或 FI52–FI53 的单尺度 32。次数按 \(\beta\) 线性增长，矩阵总维数仍可能指数大。没有以一批任意选定的局部矩阵元代替整套表示。

证明 FI78 的要点是把 FI60 中实际使用的试函数送入 \(\mathcal V_s\)。一般的有限阶 Ritz 根高于真根，单靠这个方向不能从 FI60 得 FI78。记
\[
 H_g=P_s(Mg),\quad H_{Tg}=P_s(MTg),\quad
 w_s=H_g/P_s(Mg^\sharp),\quad u_f=P_s(Mf)/H_g .
\]
对能窗内的单位 \(f\)，有 \(|u_f|\le C_b\) 和 \(0<w_s\le1\)，常数可依赖固定物理前缀。由 FI60 上方的密度比较和 \(\langle g,Tg\rangle\ge1/a_k\)，
\[
 \int p_s^{G,r}(1-w_s)
  \le \frac{\eta a_k}{(1-\epsilon)\langle g,Tg\rangle}
                 \langle Tg,\tilde T g\rangle=O(\eta).
\]
每边上 \(H_g,H_{Tg}\) 的对数梯度至多 \(C\beta\)，对 \(g\) 用闭核对角两端，对 \(Tg\) 用一步端点，再让群热卷积与左微分交换。故
\[
 |\nabla_e w_s|\le C\beta (1-w_s),\qquad
  \|u_f-w_s u_f\|_{p_s^{G,r}}\le C_b\sqrt\eta,\qquad
  \|\nabla(w_s u_f)\|_{p_s^{G,r}}\le
         \|\nabla u_f\|_{p_s^{G,r}}+C_b\beta\sqrt{q\eta}.          \tag{FI80}
\]
这里未要求 \(Tg/g\) 在稀有片上一致有界。

只在低窗内取 \(\tilde f=T^{-1} f\)，有
\(|\tilde f|\le e^{b/2+b/k}\sqrt{K_k}g\)。将 \(Mf=M T\tilde f\) 的积分核中所有依赖输出 \(X\) 的面权
\[
 e^{-\beta(1-z)}\quad\hbox{换成}\quad
        e^{-2\beta}\sum_{l=0}^N\frac{[\beta(1+z)]^l}{l!}.
\]
保留核的所有常数和输入 \(Y\) 的磁权。此时 \(X\) 上磁权为 \(M^2\)，共有 \(q\) 份磁面和 \(q\) 份电面。每面相对余项及微分降到 \(N-1\) 的余项均至多 \(2^{-N}\)。这是均值至多 \(2\beta\) 的 Poisson 变量达到 \(N\) 的上端 \((2e\beta/N)^N\)。每根边只在四份磁面与一份电面中出现，各面至多一次。所得分子 \(F_f\in\mathcal P_{5N}\)，且
\[
 |F_f-Mf|\le C_b q2^{-N} M T g,\qquad
 |\nabla_e(F_f-Mf)|\le C_b\beta q2^{-N} M T g .
\]
微分估计在求积前用乘积法则，只有触及该边的五项。所有截断均按同一规则，保持规变及平移等变。\(P_s\) 保持表示次数。由 FI77，
\[
 v_f=\frac{P_s F_f}{P_s(Mg^\sharp)}\in\mathcal V_s,\qquad
 |v_f-w_su_f|+\beta^{-1}|\nabla_e(v_f-w_su_f)|
       \le C_b q2^{-N}/\eta \le C_b\eta .
\]
这解释了为何保留 \(\eta Tg/\langle g,Tg\rangle\) 这一小项。分子误差的相对参照是 \(Tg\)。

综上，\(v_f\) 对 \(f\) 线性，真实 \(p_s^{G,r}\) 下 Gram 下端仍为 \(1-o(1)\)，因为 FI60 已给 \(u_f\) 的下端。每一向量的梯度范数至多增加 \(C_b\beta\sqrt{q\eta}=o(k^{-P})\)。固定能窗的维数一致有界。以 \(h_0\,ds\) 和 \(\rho_i^k\) 计，总平方梯度的原上端为 \(O_b(1/k)\)，由 FI60 证明中正交化前的不等式可见。三角不等式将额外平方费用控到 \(o(k^{-P})\)。对每个前缀将 \(v_f\) 正交化，沿 FI49 的证明即得 FI78。FI79 由 FI51、FI52 的同一论证给出，\(o(k^{-P})\) 可用最终的 \(K_k k^{-P}\) 覆盖。阈值仍在真实普通圆上，未要求截断的转移产生新物理表。

## 11　局部极限的一个独立核对

FI69 除了能直接用四维投影计算，还可以只在三维动量上写出。这给一条确定 FI71 磁面系数的反算，也说明固定树块内的极限约化态没有被漏去的零支撑方向。

先按单色写，三色取直和。令 \(E\) 将非树向量放到空间边上，\(A_{\rm cyc}=L d_{\rm sp}\) 是三维回路求和，\(A_{\rm cyc}E=I\)。写
\[
 v_j=e^{ik_j}-1,\quad p_j=|v_j|^2,\quad
 \sigma=\sum_{j=1}^3p_j,\quad
 \mathcal B=\sqrt{\sigma(\sigma+4)},\quad
 P_\perp=I-vv^*/\sigma .
\]
右侧乘子在三维空间边 Fourier 变换下作用，单个零点按积分处理。有
\[
 \boxed{\displaystyle
     C=A_{\rm cyc}\,\mathcal B^{-1} A_{\rm cyc}^*,\qquad
     \Xi=\tfrac14 E^*\mathcal B P_\perp E .}                       \tag{FI81}
\]
四维曲率投影的符号是 \(d_1d_1^*/(p_0+\sigma)\)。因 \(L\) 只有空间面，\(L d_1\) 只给回路向量。用 \(\int_{-\pi}^\pi (p_0+\sigma)^{-1}dk_0/(2\pi)=\mathcal B^{-1}\) 得第一式，该积分用半角正切代入即可。对第二式，将 \(E\tau\) 在每个空间动量分成纵与横。纵分量只有一个未来电面，\(\mathbb P\) 在该电方向上为一，\(Q,V_+\) 相同。每个单位横分量的 \(Q\) 为 \(1+\sigma/2\)，而 \(V_+\) 的被积式为
\[
  \frac{|-\bar v_0+\sigma/2|^2}{p_0+\sigma}
     =\frac{p_0+\sigma p_0/2+\sigma^2/4}{p_0+\sigma}.
\]
这是 \(WD\) 的时间电面系数为负一、空间曲率系数为一半时直接作用 \(d_1^*\) 得到的量。相减再对 \(k_0\) 积分即给第二式。

特别，沿一根 \(i\) 向非树边的单色动量方差是
\[
 \Xi_{ee}=
    \int_{[-\pi,\pi]^4}\frac{(\sigma-p_i)(1+\sigma/4)}
                    {p_0+\sigma}\,\frac{d^4k}{(2\pi)^4}
     =\frac12+\frac1{12}\mu_\infty([0,1]) .                      \tag{FI82}
\]
末项取 [#128 B24](../physical-probe128/README.md) 的三色磁力谱。三色相加恰好给其 B27。若在离散四维 \(n^4\) 周期格核对两种投影公式，公共零频对该方差另贡献 \(1/n^4\)，因为此频处 \(\mathbb P=0\)，未来电面单独还有单位模方。它只是有限 Fourier 核对的修正。

对任意非空固定树块，还有严格矩阵式
\[
                       4\Xi>C^{-1}.                              \tag{FI83}
\]
事实上 \(A_{\rm cyc}P_\perp=A_{\rm cyc}\)。以 \(\mathcal B^{-1/2} A_{\rm cyc}^*\) 的列空间作正交投影，\(\mathcal B^{1/2}P_\perp E\tau\) 的投影平方范数是 \(\tau^*C^{-1}\tau\)，原平方范数是 \(4\tau^*\Xi\tau\)。若相等，则有
\[
           \mathcal B P_\perp E\tau=A_{\rm cyc}^*z .
\]
右侧是三变量 Laurent 多项式，\(P_\perp E\tau\) 是有理函数。若后者有非零分量，选定其余两角为一般实数使这一分量沿第一变量不恒零，且另外两方向的 \(p_j\) 之和为正。在 \(u=e^{ik_1}\) 下，\(\sigma=c+2-u-u^{-1}\)，\(c>0\)。\(\sigma,\sigma+4\) 各有两个不同的非零单根，彼此不交，故乘积不可能是有理函数的平方。对上式非零分量平方后，圆上几乎处处成立就已是有理函数恒等式，矛盾。于是 \(P_\perp E\tau=0\)，再用 \(A_{\rm cyc}E=I\) 得 \(\tau=0\)。

例如将 \(C^{1/2}\Xi C^{1/2}\) 对角化为 \(\nu_l^2\)，先按 \(C^{-1/2}\) 改坐标再旋转，FI69 变为若干单坐标高斯核的张量积。每个的占用权是
\[
       (1-z_l)z_l^n,\quad n=0,1,\ldots,\qquad
       z_l=\frac{\nu_l-1/2}{\nu_l+1/2}\in(0,1).                  \tag{FI84}
\]
可直接将一维核
\((2\pi)^{-1/2}\exp[-(x+y)^2/8-\nu_l^2(x-y)^2/2]\)
作用于 \(e^{-\nu_l y^2/2}\exp(2t\sqrt{\nu_l}y-t^2)\)。高斯积分给 \(1-z_l\) 倍原母函数在 \(x,z_lt\) 处的值。比较系数和 Hermite 完备性即得 FI84。因此固定树块的所有振子方向在局部极限中都出现。即使如此，FI70 只给绝对迹范数误差，对极小占用权不能自动作相对误差估计。

## 12　绝大多数原读数上，对整块共振使用热圆自身的预测器

回到欧氏 FI2。这里的普通预测圆长 \(r=k+1\)，与 FI19 中目标长 \(\ell\) 可不同。给定随机切口位置后桥噪声仍取独立标准高斯。FI86 的概率按 \(r\) 圆读，不能乘 \(\ell\) 后声称整个目标圆几乎不遇异常。FI24 的真实热圆最优预测器先用于迹。FI16 的整块估计使用 \(g_k\) 的辅助预测器。本节把差异压到一小批可识别读数上，给 FI18 的所有矩阵元使用同一规则。

令 \(r=k+1,\ g=g_k\)，以 \(\nu_s=H_{s,g}H_{1-s,g}/\lambda\) 记欧氏桥的未归一密度。写 \(p_s=p_s^r,\ m_r=E_r[U\mid Z],\ m_g=\widehat U_g\)。令
\[
   {\bf u}_s=(\rho_i^{k/2}u_{s,f_i}/\sqrt{K_k})_i,\qquad
   J_s=(|{\bf u}_s|^2+|{\bf u}_{1-s}|^2)/2,\qquad
   \Phi_s=\frac{K_r p_s}{K_k\nu_s}=\langle{\bf u}_s,{\bf u}_{1-s}\rangle .
\]
由端点向量三角不等式 \(|{\bf u}_s|\le1\)，故 \(0<\Phi_s\le J_s\le1\)，且 \(J_s-\Phi_s=|{\bf u}_s-{\bf u}_{1-s}|^2/2\)。\(J_s\) 可直接用 FI3 中两只都取时长 \(s\) 或都取时长 \(1-s\) 的卷积及中间的原 \(T^k\) 算出，不需分辨任何谱根。定义
\[
   m_\theta=m_g+\min(1,\Phi_s/(\theta J_s))(m_r-m_g),
                 \qquad 0<\theta\le1/2 .                         \tag{FI85}
\]
\(K_r/(K_k\nu_s)\) 中的首根常数相消。FI47 的普通相邻片联合律和原电缝足以定义所有量。只在左右向量有较大相对偏差时才需改动 \(m_r\)。正中切口上 \(\Phi_s=J_s\)，永远保留 \(m_r\)。对每个 \(s\) 均有
\[
       \Pr_r(\Phi_s<\theta J_s)\le\frac{\theta}{1-\theta}\alpha ,
       \qquad
       \int_0^1\!\int p_s |\nabla\log\Phi_s|^2
                \le 8\beta\log(1+\alpha).                        \tag{FI86}
\]
第一式用 \(\int a_k\nu_s(J_s-\Phi_s)\le \int(a_k\nu_s-p_s)=\alpha\)。第二式的参考取端点律 \(g(X)B(X,Y)g(Y)/(\lambda\langle g,Tg\rangle)\)。普通 \(r\) 圆的端点律相对它的密度是
\[
 (1+\alpha)\frac{T^k(X,Y)}{K_k g(X)g(Y)}\le 1+\alpha
\]
（端点先按原时间键对齐）。因此端点相对熵至多 \(\log(1+\alpha)\)。FI22 的热方程证明只用参考律在给定桥片后两端独立。先留左端，再留右端，每次的相对熵增量都不超过端点相对熵。沿 FI21 的平方和即得 FI86。

以 \(\mathcal A[m]\) 记 FI7 将 \(\widehat U_g\) 换成 \(m\) 后的插入。由 FI85 的对称性，它仍然自伴。整块估计为
\[
 \boxed{\displaystyle
  \left\|T^{k/2}\big(\partial_\beta T-
           \mathcal A[m_\theta]-c_kT\big)T^{k/2}\right\|_1
   \le\frac{E_k}{\beta}
               (3+4/\sqrt\theta+2/\theta).}                      \tag{FI87}
\]
\(c_k\) 与 FI16 相同。特别取 \(\theta=\beta^{-1/2}\)，乘回 \(k\) 后为 \(O(\beta^{-1/2})\)。在同一普通圆每条缝各读一个桥位置，位置可预定或按独立于原场的规则抽取，FI86 的并集界给任一缝触发修改的概率 \(O(\beta^{-1/2})\)。没有使用沿圆的独立性。该概率论断不包含同时读取不可数个桥位置的上确界。

为证 FI87，令 \(B_s=(m_\theta-m_g)/v=\min(1,\Phi_s/(\theta J_s))\nabla\log\Phi_s\)。对任意两端 \(f,l\)，在同一 \(s\) 上写 \(U_{fl}=\overline{u_{s,f}}u_{1-s,l}\)。高斯核求一次导数给
\[
 \langle f,(\mathcal A[m_\theta]-\mathcal A_g)l\rangle
      =\frac{1}{4\beta^2}\int_0^1\!\!\int\nu_s
         (2B_s\cdot\nabla U_{fl}-|B_s|^2 U_{fl}) .               \tag{FI88}
\]
这是将平方差展开，含 \(U-m_g\) 的部分由
\(\nabla(\nu_s U_{fl})-U_{fl}\nabla\nu_s\) 给出。没有对截断函数求导。端点积分可取相同截断后按下述迹范数界通过。固定格上也可直接用 FI14 的点态后验估计，因为两份预测器的凸组合在 \(|z_e|\ge1/2\) 处仍满足该估计。

将各 \(f_i\) 置入，用 FI5、FI17 和 FI86，有
\[
 \begin{split}
 V&=\int_0^1\!\int\nu_s\|\nabla {\bf u}_s\|_{\rm HS}^2
          =\frac{\beta}{K_k}\operatorname{Tr}(T^k D_g)
          \le2\beta E_k/K_k,\\
 W&=\int_0^1\!\int\nu_s J_s |B_s|^2
      \le \frac{8\beta K_r}{\theta K_k}\log(1+\alpha)
          \le 8\beta E_k/(\theta K_k).
 \end{split}
\]
第二式用了 \(J\min(1,\Phi/(\theta J))^2\le\Phi/\theta\)。\(W\) 中 \(J_s\) 可由 \(|{\bf u}_s|^2\) 或 \(|{\bf u}_{1-s}|^2\) 代替，因为其余因子对 \(s\leftrightarrow 1-s\) 对称。未微分的秩一项用 \(|{\bf u}_s|\,|{\bf u}_{1-s}|\le J_s\)。在 FI88 上对每个点的秩一矩阵取迹范数，再用 Cauchy 与反射，得到 \(K_k(4\sqrt{VW}+W)/(4\beta^2)\)。加 FI16 即为 FI87。因此 FI19 可以换为这份预测器，只把右端乘 \(O(1+\theta^{-1})\)。对任意固定系数预算及任意保留的共振矩阵元仍成立。

若希望在全部读数上都直接使用 \(m_r\)，还够补上
\[
        \int_0^1\!\!\int_{\{\Phi_s<\beta^{-1/2}J_s\}}
             \nu_s J_s|\nabla\log\Phi_s|^2=o_{\rm 前缀}(\beta^2/k) .
 \tag{FI89}
\]
这是由 FI88 的同一迹范数界可见的充分条件。FI86 有 \(p_s\) 的权，不能据此自动删掉 FI89 的稀有部分。FI87 本身已覆盖经 FI85 规则处理的整个插入。

## 13　沿整段原时间的插入与大场余项

### 13.1　允许改变各时刻的量测

在 \(k\) 步正物理时长内，取一组 \(A_j\) 作用在第 \(j\) 张空间片上，\(\|A_j\|\le1\)，各自最多碰固定 \(m\) 根原边，位置可动。用两端 Gauss 压缩。也允许每个 \(A_j\) 取这种算子的绝对系数和至多一的组合。给复权 \(c_j\)，假设
\[
 \sum_{j=1}^k|c_j|\le C,\qquad
 \lim_{\delta\downarrow0}\limsup_{\rm orig}
        \sup_{J:\ |J|\le\delta k}\ \sum_{j\in J}|c_j|=0,          \tag{FI90}
\]
其中 \(J\) 是相邻格时刻组成的区间。则按时序有
\[
 \left\|\prod_{j=1}^k[T(I+c_j A_j)]-
         e^{\sum_j c_j\omega_0(A_j)} T^k\right\|_1\to0 .         \tag{FI91}
\]
确实在展开的任一 \(l\) 次项，带着原转移正幂的总长度 \(k\)，用指数 \(k/s\) 分给各段 \(T^s\) 的 Schatten Hölder，迹范数至多 \(K_k\)。全部 \(l\) 次权至多 \(C^l/l!\)，故只需固定 \(l\)。出现两处间距小于 \(\delta k\) 或接近两端的总绝对权由 FI90 可忽略。在余下项每个插入两边都可留出固定正比例的步数。以较短的固定偶数时长用 FI73，端点与中段尚余的 \(T\) 幂均为压缩。逐处替换为标量，误差在这些选择上一致。最后 \(\max |c_j|\to0\) 将标量积换成所示指数。此结论允许任意空间路线和任意量测基，时间开销由 FI90 给出。

### 13.2　真正的 Wilson 面权可以集中在单一时间片

令 \(Z_p=\beta(1-\operatorname{Re}P_p)\)，对每一实步分配它的电面及起片全部磁面，各算一次。令 \(T_k[c]\) 表示在 \(k\) 步正核的原路径上乘以
\(\exp(\sum_p c_p Z_p)\) 并保持原首根常数。此处 \(c_p\) 允许复数。只要
\[
              \sum_p|c_p|\le C,\qquad\max_p|c_p|\to0 ,
\]
就有
\[
 \boxed{\displaystyle
          \left\|T_k[c]-e^{(3/4)\sum_p c_p}T^k\right\|_1\to0 .}  \tag{FI92}
\]
允许许多面集中在一个时刻，或铺满原四维盒。此式给出实际面价的全阶指数插入，含任意范数一的末端测试。\(k\) 先取偶数。

证明用 [#65 TAIL J2](../../2026-12-12/innovations65/TAIL.md) 的任意多面指数矩。这里给相应的带权版。对某些固定 \(\gamma>0,C_1<\infty\)，任意有限普通圆有
\[
 E\exp\left(\sum_p u_p Z_p\right)\le \exp(C_1\sum_p u_p),
                   \qquad 0\le u_p\le\gamma .                    \tag{FI93}
\]
单边 \(c_\beta=\int e^{-\beta(1-\operatorname{Re}U)}dU\)。当一批面全为同一轴的电面时，第 \(j\) 步的真实变核 \(T_j'\) 在正算子序下至多是
\(\prod_{p\text{ 在该步}}(c_{(1-u_p)\beta}/c_\beta)\) 倍的原转移。由 [#128 §6.1](../physical-probe128/README.md) 的单边卷积比较和不同原边的张量积即得。把每步的 Schatten 指数都取为总步数，按特征值单调性相乘，原热迹相消。这一步不要求各步对易。对 \(0\le u\le1/2\)，\(\log(c_{(1-u)\beta}/c_\beta)\le C u\)，因为 \(-\beta\partial_\beta\log c_\beta\) 有界，可直接用 Haar 角积分的高斯上下端。将所有面按其所含的三条指定轴之一分组，再用普通概率的三项 Hölder，即得 FI93，例如可取 \(\gamma=1/6\)。

在任一半臂 \(D\) 上，由固定模板输入，
\[
       X_D=\sum_{p\in D}c_p(Z_p-3/4)\longrightarrow0
                           \quad\text{于普通 }k\text{ 圆的 } L^2 .
\]
对均值用一个面的极限。对方差，固定格距半径 \(R\) 内的面对应的总绝对系数积至多 \(C_R C\max|c_p|\)。半径外的协方差先取原上极限再令 \(R\to\infty\) 一致趋零，否则可挑出一列互距趋无穷的违例面，与固定模板独立极限矛盾。由 FI93，\(e^{X_D}-1\) 也在 \(L^2\) 中趋零，例如取四次矩作一致可积上端。若 \(B_D\) 是在该半臂乘 \(e^{X_D}-1\) 的插入核，则
\[
         \|B_D\|_{\rm HS}^2\le K_k E_k^{\rm ord}|e^{X_D}-1|^2 .
\]
这是固定半臂两端作 Cauchy，再以反向原臂闭合的结果。将两半臂相乘，Hilbert–Schmidt 范数乘积控制迹范数，得到 FI92。该估计按总强度计。实际所有面上的裸移位若固定非零，\(\sum |c_p|\) 达到格点数除以 \(\beta\) 的阶，超出 FI92。

### 13.3　可在四体积精度先剔除哪种大场分支

用基本面共顶点的邻接图，最大度 \(D_0\) 为绝对常数。允许另取任意固定格距的邻接。固定物理形状，普通圆有 \(O(k^4)\) 个面。对每个固定 \(P_0>0\) 可选两个常数 \(L,C_{P_0}\)，使下列事件有
\[
 \Pr_{\rm ord}\left\{\exists\text{ 连通 }S,\
            |S|\ge C_{P_0}\log k,\ 
            \sum_{p\in S}Z_p\ge L |S|\right\}=O(k^{-P_0}).        \tag{FI94}
\]
若 \(L\) 换成 \(c\beta\)，任意固定 \(c>0\)，则所需的最小面数可换成只依赖 \(P_0,c\) 和原运行斜率的常数。证明在一组 \(m\) 面上用 FI93，概率至多 \(e^{-\gamma(L-C_1)m}\)。用生成树的往返遍历，每个起面至多有 \((D_0+1)^{2m}\) 个候选，求和即得。这沿用原多面大场估计。此处还允许集合内的各面强弱差别任意。

为核对该删除对共振的费用，取一段长 \(h\asymp k\) 的实际原臂。若原臂的插入 \(F\) 满足 \(|F|\le C k^d\)，把臂内有 FI94 证据的路径记为 \(\mathcal B\)。对齐后的普通臂上有
\[
       \|T_h[F\,{\bf1}_{\mathcal B}]\|_{\rm HS}
           \le C k^d\sqrt{K_{2h}\Pr_{2h}^{\rm ord}(\mathcal B)}
                      =O(k^{d-P_0/2}).                           \tag{FI95}
\]
同样固定两端 Cauchy，另一半闭合原 \(h\) 步。对 FI18 的每一项，先将两侧谱幂的整数部分连到中间原步，其余小数幂只用范数至多一。中间 \(\partial_\beta T\) 对应的电面、半份磁面和共同归一导数均为 \(O(q)\)，因为面价有界，首根对数导数用正首态夹住同一界。故取 \(d=3,\ P_0>8\) 后，FI95 乘 \(k\) 仍为 \(o(1)\)。同样可先从整段 \(k\) 步导数删去该事件，以 \(d=4\) 直接计 Hilbert–Schmidt 费用。取任意一批矩阵元只会缩小该范数。若在闭合迹中使用普通或平移缝，可把最小证据收入固定有限批相交短臂之一。具体将大连通集的一棵树从叶端分成大小在 \(m\) 到 \((D_0+1)m\) 的连通块，\(m\) 为所需最小面数。每次截取最深的至少 \(m\) 点子树，其各子树不足 \(m\)，最后不足 \(m\) 的余块并给一个相邻块。至少一块达到原平均值，时间直径 \(O(m)=o(k)\)。用每段 \(k/2\) 左右的短臂覆盖，把缝搬出该臂，另一臂连同平移按 Hilbert–Schmidt 范数计即可。

FI95 是先对未截断积分求导、再删去所得插入中的坏路径。若先截断再微分，移动边界的导数另计。平移闭合仍按未归一迹或普通 \(K_\ell\) 支付，未允许除以任意小的平移迹。

因此在真实物理前缀上，大于上述大小且平均面价超限的连通区域无法单独产生 FI18 的有限物理共振费用。无需假设每根边都在一个坐标邻域内。留下的场仍可有许多彼此分散的小块，也允许在大区域内有很弱但一致的曲率。FI94 不排除这两类效应。

## 14　反查、限序和复算

**圆群与三色 Maxwell。** \(U(1)\) 的伴随交换子为零。FI39、FI63 的 \(4/5\) 项在圆群上消失。对三色 Maxwell，颜色仅使每个横振子的相同频率多出副本。每个有非零纵标记的自由横振子可取旁观动量为零。在格距 \(a\) 的盒上，记纵向格数为 \(N_x\)，最低纯纵动量的横振子有
\[
   \omega=2\operatorname{arsinh}(\sin(\pi/N_x)),\qquad E=\omega/a.
\]
在方盒 \(x=Y\) 先作连续极限，有 \(YE\to2\pi\)。在每个固定 \(x,Y,Z\) 先按同样顺序加细，保持 \(Y,Z\) 再送 \(x\to\infty\)，有 \(YE\to2\pi Y/x\to0\)。两个检验都不满足 32。这里的“纵”只指动量方向。对真紧 \(U(1)\) 限于有相应 Maxwell 控制的非零频率通道，平坦角、通量和可能的相分支分别处理。具体裸值与通道条件见 [#106 CONTROLS](../../2026-12-14/physical-neutral106/CONTROLS.md)。没有将所有紧圆群的完整热表等同于自由振子表。

还能在单一实振子上直接查 FI32 与 FI24。用核
\[
   \exp[-\beta(x-y)^2/2-\beta\,\sinh^2(\omega/2)(x^2+y^2)] .
\]
归一转移的梯级为 \(e_j=j\omega\)，真空波函数正比于 \(e^{-\beta\sinh(\omega)x^2/2}\)，由高斯积分和多项式最高次项即得。令 \(d=e^\omega-1\)。FI2 的真空桥精度为
\[
 \lambda(s)=\beta d\left(\frac1{1+sd}+
                           \frac1{1+(1-s)d}\right),\qquad
         \int_0^1\lambda(s)ds=2\beta\omega .
\]
一维加权 Laplace 的第 \(j\) 个非常数根为 \(j\lambda(s)\)，故 FI32 取等。普通 \(r\) 步圆的相同精度低一因子 \(\tanh(r\omega/2)\)，可由时间圆协方差
\(\cosh((r/2-j)\omega)/(2\beta\sinh\omega\,\sinh(r\omega/2))\)
代入 FI2。其 Fisher 差非零，而换变量 \(x\mapsto\sqrt\beta x\) 后热和对 \(\beta\) 的导数为零。FI24 的误差在固定格上必须保留。

**四维共形。** 有限、非平凡的尺度不变热表在相同比例上可以有常数 \(X,J\) 和 \(d=\log(K_1/K_2)>0\)。于是 S1 成立而 \(d\) 不趋零，FI28 的增量甚至可全为零。FI24–FI29 要保留起点，FI69–FI84 只用固定格点数的模板。两者都没有把局部高斯极限当作决定长距离行为的符号。对有相应真实热表的四维共形对照，同样不得单凭这些条件断言首指数归零。

**固定临界周期的 Ising 对照。** 若固定 \(Z=Z_c\) 时出现三维 Ising 临界行为，标记下端可以随另两空间边增长而趋零。FI34、FI53、FI66 和 FI79 只能在同一个固定 \(Z\) 的参考盒和纵长盒上调用。先固定 \(Y,Z\) 令纵长增加，以及再放大 \(Y\)，均与三根边同比放大不同。这里没有从固定形状的 S1 或场的局部角尺度给临界表加隙。若该表确有 \(m_G(Z_c)=0\) 并满足 #114 的其余假设，任何足以给 FI35 的 32 检验都必有一项达不到。

**限序。** FI8、FI15、FI16、FI20–FI26、FI32、FI48–FI50、FI57–FI61、FI63–FI64、FI85–FI88 是有限格上的关系，带正下端的地方保留所列参数范围。FI27–FI30 先按同一有限格积分，紧裸位移段用原热迹上端，再按同一历史先格距后外盒取限，最后才放大物理层 \(n\)。FI33–FI35、FI51–FI53、FI62、FI65–FI67、FI79 按每张固定物理盒先取原限序，再在同一张极限表中使用。FI68–FI84 中涉及低能压缩、表示截断及无限格投影的结论按所列固定物理前缀取限。仍没有沿一个单独有限格或一种任选的新提取证明 S1、\(b_n\to0\)、单尺度 32 或四维质量隙。

**复算。** 在此目录运行 `python3 -I -B check.py`。只用 NumPy、SciPy，导入前设定单线程，不写缓存或外部数据。本次运行通过 1,323 项断言，约 1.3 秒。各项所测对象如下。

* 共轭规下的一根真实 \(SU(2)\) 电核，另配 \(V(X)=1-\operatorname{Re}X\)。按三球特征标、缩放 Bessel 与独立角积分核对 FI3–FI16、FI20–FI26、FI85–FI88。FI8 两个参考的低窗矩阵最大绝对误差约 \(7.6\times10^{-13},7.2\times10^{-13}\)。另以变化的 \(\beta\) 积分核对 FI28 的符号，以有限正权乘积核对 FI93、FI95。
* 群热核和正余段的径向模型核对 FI60–FI61 及有限表示的广义根。稀释量在该检验中取常数，FI57 的真正原核尾由布朗桥估计给出。双峰循环模型是四根 \(SU(2)\) 边的 \(\cosh(11\operatorname{Re}P)\) 密度，直接核对 FI63 的两份交叉项。把多项式次数从 20 提到 60，最大相对正根从约 \(0.809142\) 升到 \(0.999820\)。这演示了任意低次截断可能漏项。该双峰密度只作算式检查。
* 周期 \(4^4,5^4,8^4\) 上直接构造四维 curl 投影、三根共树基回路和改动的半权。核对 FI69 的反射交叉项、条件高斯配方与 FI82 的零频修正。用独立的一维高斯积分查 FI84。另查非交换正传播的前缀和、同一局部算子两端导数、反馈截断的实际触发、方盒与固定 \(Y\) 两序。上述数值均不充当真实原物理前缀的红外估计。
