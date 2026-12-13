# 当谱底为零，时间 Gram 还读到什么

[第 86 轮 (57)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/b18518e71c0417c052c6e3eec03a0a42d7b6f456/research/physical-shear86-2026-12-13/math_tools/handoffs/2026-12-13/physical-shear86/MUNTZ.md) 给出正谱底的根指数。[KERNEL](KERNEL.md) 在正谱底补上首项。这里处理另一种情况。谱底为零而密度仅按幂和慢变因子消失时，可以定出不同的首项。同时给出正谱底和能量窗都按 $1/(2\sum t_i)$ 靠近零的校准。

## 1　陈述

令 $a\ge1$，$\rho(x)>0$ 在正半线非降、在无穷有多项式上端，且满足
$$
 \lim_{x\downarrow0}\frac{\rho(yx)}{\rho(x)}=y^{a-1}\quad(y>0).
$$
允许任意正紧段中每行不同的 $n$ 个时间节点。沿用 $A=2\sum_i t_i$ 和 $\mathcal V_n$。令
$$
 \mathcal L_n(r)=\sup_{p\in\mathcal V_n\setminus\{0\}}
      \frac{|p(-r)|^2}{\int_0^\infty |p(x)|^2\rho(x)\,dx}.
$$
对任意 $\tau_n\ge0,\ \tau_n\to\tau<\infty$，
$$
 \boxed{\quad\lim_n\frac{\rho(1/A)}A\,\mathcal L_n(\tau_n/A)
   =\int_0^1 \mathcal J_a(-\tau s)^2s^{a-1}\,ds,\qquad
   \mathcal J_a(x)=\sum_{j\ge0}\frac{(-x)^j}{j!\Gamma(a+j)}.\quad}      \tag{H1}
$$

特别是未移动的 $\rho$ 所定义的 $C(t)$、$\omega$ 和 $D_n$ 有
$$
 \lim_n\frac{A C(2l)D_n}{\rho(1/A)}=\Gamma(a)\Gamma(a+1).              \tag{H2}
$$
若 $\rho(x)=x^{a-1}$，则 [EDGE](EDGE.md) 的 $k_a$ 满足
$$
 k_a\sim\frac{A^a}{\Gamma(a+1)},\qquad
 k_a w_a(v/A)\longrightarrow\frac{v^a}{\Gamma(a+1)^2}.                \tag{H3}
$$
当 $v^a<\Gamma(a+1)^2$，充分大阶时 (E1) 自动成立。$a=19/4$ 时分母 $\Gamma(23/4)^2\in(6206,6207)$，同一窗宽 $v/A$ 在 $v\le6$ 时可用 (E2)。这里随 $n$ 变化的是**参考幂律**和节点的常数。将它用于真实剪切，只要求 (E2) 的非降性，并不要求真实谱是幂律。

对 $\rho(x)=x^{a-1}$，(H1) 等价于把 $G_a$ 两边的全一向量改成 $\exp(\tau_n t_i/A)$，再把 (H3) 的第一式右端乘以
$$
  a\int_0^1\big[\Gamma(a)\mathcal J_a(-\tau s)\big]^2s^{a-1}\,ds .
$$
这是 $C(t)=e^{-t\tau_n/A}\Gamma(a)/t^a$ 的合流校准。固定一个正质量同时让 $\tau_n$ 无界的情形不能在 (H1) 中直接取极限。若 $\rho(x)=e^{-1/x}$ 靠近零，则 (H1) 的前提不成立，无隙尾可比每个幂律都小。

## 2　压缩后能出现的所有极限

以下以 $y=A x$ 作横坐标，记 $\Phi_n(y)=p_n(y/A)$，$w_n(y)=\rho(y/A)/\rho(1/A)$。归一 $\int|\Phi_n|^2 w_n=1$，那么 $\|\Phi_n\|_{L^2(dy)}$ 一致有界。因为半线未加权时 $\sup_{y\ge0}|\Phi_n(y)|^2\le\|\Phi_n\|_2^2$，这是 [MOMENT §2](MOMENT.md) 缩放后的结论。$y<1/2$ 至多占一半，而 $y\ge1/2$ 有 $w_n(y)\ge w_n(1/2)\to2^{1-a}$。

令 $f_j$ 为原正交基，$I_j=[A_{j-1}/A,A_j/A]$，$\delta_j=2t_j/A$。在短段 $I_j$ 上置
$$
 L_n(s,y)=f_j(y/A)/\sqrt{2t_j}.
$$
公共端点任取一侧。对任意 $y$ 的复紧集，
$$
                  L_n(s,y)\longrightarrow\mathcal J_1(sy)
                  \quad\text{在 }[0,1]\text{ 上一致}.                 \tag{H4}
$$
事实上 [MOMENT §2](MOMENT.md) 生成函数把 $z$ 换成 $z/A$，对固定 $|z|\le2$ 的对数一致为 $s z+O(1/A)$，因为单节点有界而 $\sum t_j^2=O(A)$。逐项收敛和 Cauchy 界再除以阶乘即给 (H4)。缩放正交基为 $\sqrt{\delta_j}L_n$。若其系数为 $b_j$，则
$\Phi_n(y)=\int_0^1 L_n(s,y)h_n(s)\,ds$，其中 $h_n=b_j/\sqrt{\delta_j}$ 于 $I_j$，范数有界。抽弱收敛子列可得局部一致的极限
$$
                \Phi(y)=\int_0^1 \mathcal J_1(sy)h(s)\,ds .            \tag{H5}
$$
Fatou 给 $\int|\Phi(y)|^2 y^{a-1}dy\le1$。只在这里使用了下端的紧性。

## 3　极限空间与点值常数

定义
$$
        \mathcal H_a g(y)=\int_0^\infty \mathcal J_a(sy)g(s)s^{a-1}ds .
$$
这是 $L^2(\mathbb R_+,s^{a-1}ds)$ 上的等距对合。下述计算也固定了 [Hankel 变换](https://dlmf.nist.gov/10.22#v) 的因子。对任意 $z>0$，将 $e^{-zs}$ 送到 $z^{-a}e^{-y/z}$，逐项积即可。两个指数函数的内积保持，且正指数族稠密，因一份正缓冲后的 Laplace 变换确定有限测度。于是由闭包得到等距对合。对有限支撑的平方可积 $g$，积分式与闭包一致，配所有指数后用同一唯一性即可。

(H5) 中具有有限 $y^{a-1}$ 范数的函数恰为 $\mathcal H_a g$，其中 $g$ 支撑在 $[0,1]$。对 $a=1$ 显然。对 $a>1$，先证明在 $s\in[0,1]$ 光滑且靠近 1 为零的函数族上，$\mathcal H_a g=\mathcal H_1 h$，当
$$
 h(v)=I^{a-1}g(v),\qquad
 I^\alpha g(v)=\frac1{\Gamma(\alpha)}
             \int_v^1(s-v)^{\alpha-1}g(s)\,ds .
$$
将级数逐项积分用 Beta 恒等式即可。反之取整数 $k>a-1$，对相同类型的 $h$ 用 $g=I^{k-(a-1)}(-\partial_v)^k h$。Beta 恒等式及在 1 处的零边界给 $I^{a-1}g=h$。这些函数在 $L^2(s^{a-1}ds)$ 的 $[0,1]$ 支撑子空间稠密，且 $I^{a-1}$ 从该空间到平 $L^2$ 连续。例如其像 $\Phi=\mathcal H_a g$ 在 $0\le y\le1$ 有界点值范数，在 $y\ge1$ 可直接用带权范数，因此 $\|h\|_2=\|\Phi\|_2\le C_a\|g\|_{2,a}$。由闭包得一个方向。

反方向需要在带权范数逼近 (H5)。将 $h(|x|^2)$ 视为二维单位盘内的径向函数，其归一 Fourier 变换 $(1/\pi)\int e^{-2i\xi\cdot x}\cdot\,dx$ 恰为 $\Phi(|\xi|^2)$。先将原函数向内收缩，傅里叶端是伸缩及常数因子，在权 $1+|\xi|^{2(a-1)}$ 的 $L^2$ 下连续。再卷一个充分小的径向光滑单位质量核，频域由有界收敛可逼近。这样得到光滑且远离边界 1 的径向函数，写作 $h_\epsilon(|x|^2)$，$h_\epsilon$ 在零处也光滑。上面的逆构造与 $\mathcal H_a$ 等距性给带权闭包。用有限支撑的积分核连续性可恢复全部复点值。

由此，赋值 $\Phi\mapsto\Phi(-\tau)$ 的平方范数正是 (H1) 的积分。第 2 节的极限论证给出上端。

## 4　用原节点达到下端

在 (H5) 中先取
$$
                h(s)=\sum_\nu h_\nu e^{(s-1)/c_\nu},
           \qquad c_\nu>0\text{ 互异},\quad h^{(k)}(1)=0\ (k<2d).
$$
$d$ 取充分大的正整数。记 $\alpha_\nu=c_\nu h_\nu$，$R(z)=\sum\alpha_\nu/(z-c_\nu)$，则 $R(z)=O(z^{2d})$ 于零点。$B(z)=\prod_i(z-t_i)/(z+t_i)$。构造
$$
  \widehat\Phi_n(z)=
       \sum_\nu \alpha_\nu\,\frac{B(Az)-B(Ac_\nu)}{z-c_\nu}.             \tag{H6}
$$
右端的极点只在 $-t_i/A$，且为简单极点，所以逆 Laplace 就是许可的 $\Phi_n$。在 $\Re z>0$，$B(Az)\to e^{-1/z}$，(H6) 趋于
$$
  z^{-1}\int_0^1 e^{-s/z}h(s)\,ds ,
$$
即 (H5) 的 Laplace 变换。边界 $z=i y,\ y\ne0$ 上同样成立，且有 $C/(1+|y|)$ 的上端。由 Plancherel 得平 $L^2$ 收敛。由 (H4) 的紧性和 Laplace 唯一性还有局部一致收敛。

在 $0<|y|\le1$，$B(i A y)$ 关于 $y$ 的 $j$ 次导数模至多 $C_j|y|^{-2j}$。事实上 [KERNEL §5](KERNEL.md) 的对数导数法给各项 $C_j A^{j+r}/(1+A|y|)^{j+r},\ 1\le r\le j$。乘入 $R$ 在零点的零次后，(H6) 的 $d$ 次导数一致有界，在无穷为 $O(1/|y|)$。因此 $\int y^{2d}|\Phi_n(y)|^2dy$ 一致有界。按单调性和固定倍率 2 的比值，存在固定 $D$，使所有充分大 $A$ 上 $w_n(y)\le C(1+y)^D$。确实，在 $1/A$ 至某个固定 $s_0$ 间逐次翻倍，每次至多 $2^D$ 倍，同时 $\rho(1/A)\ge c A^{-D}$。此后使用 $\rho$ 的多项式上端，按需增大 $D$。取 $2d>D$ 即可先截尾再用局部收敛，得到带权范数平方收敛到 $\int|\Phi|^2y^{a-1}dy$。

最后，这些 $h$ 的像在第 3 节带权空间内稠密。只需逼近光滑且在 1 附近为零的函数。令 $v=e^{s-1}\in[e^{-1},1]$，将对应的函数除以 $v(1-v)^{2d}$ 后用多项式作 $C^{2d}$ 逼近，乘回。多项式由逼近最高阶导数再逐次积分得到。展开后是 $c_\nu=1/\nu$ 的许可有限和。在盘上补零时，边界导数至 $2d-1$ 为零，故由 Plancherel 与整数阶导数可得所需带权逼近，增大 $d$ 使 $2d\ge a-1$。点值亦收敛。先固定一个这样的有限和，再送 $n\to\infty$，最后对它们取上确界，得 (H1) 的下端。

## 5　校准与使用限制

运行 **python3 -B hankel.py**，核对 [hankel-table.json](hankel-table.json) 中移动阈值的有限阶、极限级数和单点精确对照。带四次根的非整数指数另见 [edge-table.json](edge-table.json)。$a=1$ 且 $\tau=0$ 在每一阶就是 $k_1=A$。$\tau=0,\ a=4$ 的常数分母为 $576$。$a=19/4,\ v=1$ 在 (H3) 中的极限小于 $1/6206$，但第 24 阶参考值与其极限之比仍在 1.429 和 1.430 之间。

(H1) 是独立解析推导，未声称文献首创。它把一段正时间上的全表收缩率与**有具体形状的无隙尾**相接。仅凭它不能区分任意慢变修正和足够轻的无隙底，亦不提供 Wilson 的真实低能输入。选定幂律参考后若用一把固定方向读 (E2)，还须另付相应的 $d(c)$。
