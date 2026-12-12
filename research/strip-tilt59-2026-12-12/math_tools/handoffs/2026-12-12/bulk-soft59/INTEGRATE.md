# 两层轴规中的加权力估计

本页给 [BOOTSTRAP](BOOTSTRAP.md) 用的两个分部积分界。全程采用 [SHELL](SHELL.md) 记号。所有导数都是在原场的正边上左乘，散度相对于原乘积 Haar。矩范数是未截断的原 Wilson 范数。写 \(u\lesssim_* v\) 表示 \(u\le C[\log(2+\beta)]^C v\)，允许常数依赖固定矩阶、群、尺度幂和固定的盒倍数。各个界对所有固定 \(1\le m<\infty\) 分别成立，涉及乘积时可用更高固定矩阶。离散的中心、边和面均取基点距离，有限个取向与颜色吸收到常数。

## 1　两个尺度与三种权重

设
\[
  2\le r\le R\le \beta^{1/3},\quad
     w=\sqrt{R/\beta},\quad \theta=Rw\le1,\quad
     \sigma=R/\sqrt\beta=w\sqrt R .
\]
均可取整数半宽。支持均在某固定倍 \(R\) 的中央盒内，原大树负角点取更远的固定倍 \(R\)，使全部可能非零的原场方向不与其第四坐标为 \(-H\) 的超面相交。所有局部盒、截断和路径均在周期内无绕圈地读取。定义
\[
        U_j(x)=(1+|x|)^{-j},\qquad
        K_R(x)=U_3(x){\bf1}_{|x|\le C_0R},
\]
\(C_0\) 可按各个支撑选较大的固定常数，\(K_r\) 同理。由 [PRODUCT (9)](../strip-tilt59/PRODUCT.md) 与 [RECTANGLE §2](RECTANGLE.md) 的移段，每条确定的大框架直段 \(\gamma\) 长 \(l\le C R\) 时满足
\[
 \|V_e-I\|_m\le C_m w,\quad
 \left\|I-\prod_{\gamma}V_e\right\|_m\le C_m w\sqrt l,\quad
 \left\|\sum_\gamma A_e\right\|_m\le C_m w\sqrt l .              \tag{131}
\]
最后一式将每个精确前缀与单边增量相乘再求和，多付 \(C_m w^2 l^{3/2}\)，由 \(lw\le C\) 吸收。负向直段可反读并对加性和换号。

固定一个待求和的中心 \(z\)。对每张参与的面 \(f\)，小树以 \(f\) 为中心，负角距为固定大倍 \(r\)，用相同轴序，路径记为 \(P'_x\)，大树记为 \(P_x\)。定义
\[
 k_{fa;e}=h_{f,r}(e)\operatorname{Ad}_{(P'_x)^{-1}P'_f P_f^{-1}}T_a,
       \qquad \widetilde Y_{fa}=(k_{fa;e})_e,\qquad e=(x,y),        \tag{132}
\]
其中 \(P'_f,P_f\) 走到面基点，\(h_{f,r}\) 是 [SHELL (108)](SHELL.md) 用小半径的标量截断势。下式中 \(b\) 是三类之一的实权重，颜色 \(T_a\) 取固定正交基，
\[
                         Z=\sum_{f,a} b_{fa}\widetilde Y_{fa}.
\]
若用到顶点势，固定光滑截断 \(\chi\) 支撑于大树中央，尺度 \(R\)，置
\[
            \phi=G d_0^*(\chi A),\qquad G=(-\Delta)^{-1}
                       \quad\text{在 }\mathbb Z^4\text{ 上},          \tag{133}
\]
\(d_0\) 为从起点到终点取差。可在伴随指数中用 \(\psi_f=\phi_f\) 或 \(\psi_f=\phi_f-\phi_z\)。以下颜色内积的 \(T\) 为任意固定单位向量。

* 第一类令 \(b_{fa}=c_f\langle T,\operatorname{Ad}_{\exp\psi_f}T_a\rangle\)，取任意确定系数 \(|c_f|\le C K_R(f-z)\)，记 \(M=1\)。
* 第二类令 \(b_{fa}=c_f\langle T,(\operatorname{Ad}_{\exp(\phi_f-\phi_z)}-I)T_a\rangle\)，取 \(|c_f|\le C U_4(f-z){\bf1}_{|f-z|\le C_0R}\)，记 \(M=w\)。
* 第三类为 [SHELL (113)](SHELL.md) 的单行 \(b_{fa}=B_{zT,fa}\)，大半径 \(R\)，记 \(M=w\)。换言之，每一项等于带号的 \(h_{z,R}(e)\langle T-\operatorname{Ad}_{V_{\rm pre}}T,T_a\rangle\)，其中前缀在面 \(f\) 的四条边内。

本页证
\[
                     \|\sqrt\beta\,ZS\|_m
         \ \lesssim_*\ \begin{cases}1&M=1,\\ R^{-1}&M=w.\end{cases} \tag{134}
\]
这里只对全场取矩，不对固定的外部条件宣称逐点成立。

## 2　顶点势与直段导数

由 [shell_flux](../../../../scalar/shell_flux.md) 的 Fourier 分割，\(Gd_0^*\) 核为 \(O(U_3)\)，一、二阶差分为 \(O(U_4),O(U_5)\)。对盒内 \(u,v\)，有
\[
              \|\phi_u\|_m\le C_m \sigma,\qquad
      \|\phi_u-\phi_v\|_m\le C_m w\sqrt{1+|u-v|}.                   \tag{135}
\]
证明如下。在半径 \(l\) 的二进光滑环上，将核乘上 \(\chi\) 和环截断，模至多 \(Cl^{-3}\)，一阶差分至多 \(Cl^{-4}\)，其中 \(1\le l\le C R\)。每个边方向沿其对应轴作 Abel 求和，\(O(l^3)\) 条线各有端值和总变差 \(O(l^{-3})\)，由 (131) 得 \(C_m w\sqrt l\)。差核在 \(l\ge 4(1+|u-v|)\) 的环上多得 \(C|u-v|/l\)，来自一次差分和二次差分。近区分别按两中心拆环，外区用共同截断，分界处的截断差分也至多 \(C/l\)。按几何级数相加得 (135)。

以下为避免把系数求导两次，记 \(D_X\) 表在当前点把原边左旋系数 \(X_e\) **冻结**后的方向导数。\(D_{X'}D_X\) 的两个方向均冻结，次序固定。若 \(X\) 本身是向量场，计算实际复合导数时另加 \(D_{X'(X)}\)。设 \(X\) 支撑在中央，有
\[
                    \|X_e\|_m\lesssim_* c U_2(e-u)                 \tag{136}
\]
对某一中心 \(u\) 和所有固定阶成立。中心可以与 \(z\) 不同。由 \(\sum_{\rm 直段}U_2(e-u)\le C\)，任意固定数直段乘积的一次导数费用为 \(C c\) 乘对数幂。若另一个 \(X'\) 有包络 \(c'U_2(e-u')\)，混合二次费用为 \(Ccc'\) 乘对数幂。这两条对任意取向、交叠和取逆仍成立，逐个插入生成元再用 Hölder 即可。单个原边的单位导数 \(D_i\) 也可充当第二方向，费用取一。

写 \(v_\perp=(v_1,v_2,v_3)\)，
\(\tau_u(v)=(1+|v_\perp-u_\perp|)^{-1}\)。大树仅末段可能与 \(X\) 支撑交叠。沿末段求和，故
\[
 \|D_XV_e\|_m\lesssim_*c\,\tau_u(e),\qquad
 \|D_{X'}D_XV_e\|_m\lesssim_*cc'\,\tau_u(e),\qquad
 \|D_X\phi_v\|_m\lesssim_* c,\quad
 \|D_{X'}D_X\phi_v\|_m\lesssim_*cc'.                               \tag{137}
\]
后两项对 \(Gd_0^*\) 取绝对值，用 [SHELL (117)](SHELL.md) 的
\(\sum_e K_R(e-v)\tau_u(e)\le C\log(2R)\)；第一方向始终保留一次横向衰减。交换冻结方向的次序同样成立。单个中央原边导数也满足此式。以下 \(D_i\) 只在中央非零分量上使用。

由 (131)、(135)、(137) 和群上指数的前两阶导数一致有界，有
\[
 \begin{split}
 \|b_{fa}\|_m&\lesssim_* M K_R(f-z),\\
 \|D_X b_{fa}\|_m&\lesssim_*c K_R(f-z),\\
 \|D_{X'}D_X b_{fa}\|_m&\lesssim_*cc' K_R(f-z).                    \tag{138}
 \end{split}
\]
指数导数的上端可由矩阵指数的有序积分公式得到，Lie 代数中各指数均酉。对小权重 \(M=w\) 还有一条重要的改进。若 \(X\) 的中心就是 \(z\)，
\[
               \sum_{f,a}\|D_X b_{fa}\|_m\lesssim_* c .             \tag{139}
\]
第二类直接用 \(\sum U_4\le C\log(2R)\) 和 (137)。第三类每项保留 \(c K_R(f-z)\tau_z(f)\)，仍只需 \(C\log(2R)\)。此处求和费用从 \(R\) 降为对数幂。

小树系数满足逐项的确定上界 \(|k_{fa;e}|\le C K_r(e-f)\)，其 \(D_X,D_{X'}D_X\) 导数矩分别至多 \(c K_r(e-f),cc'K_r(e-f)\) 乘对数幂，由三条树路的直段分解得到。此外
\[
                         |\operatorname{div}\widetilde Y_{fa}|\le C.
                                                                    \tag{140}
\]
确实 \(P'_x\) 不含出发边 \(e\)，故在对本边的导数中只须计算两条**共同的**路径 \(P'_f,P_f\) 上的边。沿固定条数直段对 \(K_r(e-f)\) 求和有界。这里未把随机颜色旋转后的方向当成零散度。

## 3　第一层散度中的颜色抵消

由 (138)、(140)，
\[
 \operatorname{div} Z
   =\sum_{f,a}\big(\widetilde Y_{fa} b_{fa}
                         +b_{fa}\operatorname{div}\widetilde Y_{fa}\big).
\]
第一类右端矩至多 \(R\) 乘对数幂。第二类第一项以 \(U_4\) 和 (137) 界，第二项以 \(wR\le1\) 界。第三类还需改进。对 \(\widetilde Y_{fa}\)，在每条边 \(e=(x,y)\) 的大框架中，
\[
   \|\operatorname{Ad}_{P_x} k_{fa;e}-h_{f,r}(e)T_a\|_m
                            \le C_m\sigma K_r(e-f).                \tag{141}
\]
实际上若 \(o\) 为小树角点，令 \(\bar P_x=P_oP'_xP_x^{-1}\) 是沿小树读取大框架 \(V\) 的路径积。则旋转矩阵恰为 \((\bar P_x)^{-1}\bar P_f\)，由 (131) 对这两条至多四段的路得 (141)。

沿 \(\widetilde Y_{fa}\) 变分时，\((\widetilde Y_{fa}P_x)P_x^{-1}\) 等于到 \(x\) 的大树路径上 \(\operatorname{Ad}_{P_s}k_{fa;e}\) 的和，\(s\) 为每边起点。沿这些直段求和，(141) 将其写成有界实数乘 \(T_a\) 加 \(O_{L^m}(\sigma)\)。对每条变换后边的左平凡化导数，再加本边和终点的贡献，由 (131) 得同样的式子，因 \(\operatorname{Ad}_{V_e}T_a-T_a=O_{L^m}(w)\)。每个面前缀由固定至多四条有向边构成，其左平凡化导数也有同一形式。故第三类 \(\widetilde Y_{fa} b_{fa}\) 的主项精确为零，使用了
\(\langle[T_a,D],T_a\rangle=0\) 对任意 \(D\) 成立。其余每项矩至多 \(C_m\sigma K_R(f-z)\)。合计
\[
  \|\operatorname{div} Z\|_m
      \lesssim_*\begin{cases}R&M=1,\\1+\sigma R&M=w.\end{cases}    \tag{142}
\]

## 4　第二层散度与两次积分

记 \(W_e=Z(Z_e)\) 为原左旋系数沿 \(Z\) 的实际一阶导数，由此定义向量场 \(W\)。略去固定颜色与方向因子。用 (138) 和 \(K_R*K_r\le C U_2\)，得
\[
 \|Z_e\|_m\lesssim_* M U_2(e-z),\qquad
 \|D_X Z_e\|_m\lesssim_* c U_2(e-z),\qquad
 \|D_{X'}D_X Z_e\|_m\lesssim_*cc' U_2(e-z).
\]
因此 \(\|W_e\|_m\lesssim_* M U_2(e-z)\)。将 \(W(W_e)\) 拆为冻结的 \(D_WD_Z Z_e\) 与 \(D_{W(Z)}Z_e\)，其中 \(W(Z)\) 的包络为 \(M U_2(\cdot-z)\) 乘对数幂。前项的系数一范数至多 \(C M^2 R^2\) 乘对数幂，因为 \(\sum U_2\le C R^2\)。后项在大权重时同样至多 \(R^2\) 乘对数幂。小权重时，对任意以 \(z\) 为中心的 (136)，有
\[
 \sum_e\|D_X Z_e\|_m\lesssim_* cr+c M R r .
\]
这里第一项先用 (139) 再用 \(\sum K_r\le Cr\)，第二项求导小树系数，使用 (138)。取 \(X=W(Z)\)，则 \(c=M=w\)，两项均有界至对数幂。综上
\[
          \sum_e\|W(W_e)\|_m
              \lesssim_* \begin{cases}R^2&M=1,\\1&M=w.\end{cases} \tag{143}
\]

散度计算要先拆开
\[
 W=\sum_{f,a}(Z b_{fa})\widetilde Y_{fa}
                      +\sum_{f,a} b_{fa}(Z k_{fa;\cdot}).
\]
第一和的散度矩至多 \(R\) 乘对数幂。具体地，对 \(\widetilde Y_{fa}(Zb_{fa})\)，冻结的混合二次导数按 (138) 界，另一个方向 \(\widetilde Y_{fa}(Z)\) 有 \(U_2(\cdot-z)\) 包络乘对数幂，故总费用至多 \(K_R(f-z)\) 乘对数幂。对 \((Z b_{fa})\operatorname{div}\widetilde Y_{fa}\) 用 (140)。第二和逐边求导，\((D_i b_{fa})(Z k_{fa;i})\) 的矩至多 \(M K_R(f-z) K_r(i-f)\) 乘对数幂。另一项 \(b_{fa} D_i(Z k_{fa;i})\) 中，冻结混合导数费用至多 \(M K_r(i-f)\) 乘对数幂，方向 \(D_i Z\) 则有 \(U_2(\cdot-z)\) 包络乘对数幂，故整项仍至多 \(M K_R(f-z) K_r(i-f)\) 乘对数幂。因此
\[
                   \|\operatorname{div} W\|_m
                                  \lesssim_* R+M Rr .             \tag{144}
\]

对任意光滑原场方向 \(D\)，[SHELL §6](SHELL.md) 在偶数阶 \(l\ge2\) 给出
\[
       \|D S\|_l\le C_l\left(\beta^{-1}\|\operatorname{div}D\|_l
                                    +\beta^{-1/2}\|D^2 S\|_{l/2}^{1/2}\right).
\]
先取 \(D=W\)。冻结部分按每面二阶型有界及 \(\sum U_2^2\le C\log(2R)\) 控制，系数变化部分用 (143) 和 \(\|\nabla_e S\|_m\le C_m/\sqrt\beta\)。得
\[
 \|W^2 S\|_m\lesssim_* M^2+
          \begin{cases} R^2/\sqrt\beta&M=1,\\1/\sqrt\beta&M=w.\end{cases}
\]
大权重时 \(\|WS\|_m\lesssim_*1\)。小权重时由 (144)
\[
       \|WS\|_m\lesssim_* R/\beta+w/\sqrt\beta+\beta^{-3/4}
                                           \lesssim_*R^{-2},
\]
最后用 \(R^3\le\beta\)。再次取 \(D=Z\)，
\(\|Z^2 S\|_m\lesssim_* M^2+\|WS\|_m\)。由 (142) 和
\(\beta^{-1/2}(1+\sigma R)\le C/R\)，得到 (134)。所有阶均可用更大的偶数阶代替。两次积分的目标都是光滑函数，(133) 只对有限个随机输入作确定线性运算。
