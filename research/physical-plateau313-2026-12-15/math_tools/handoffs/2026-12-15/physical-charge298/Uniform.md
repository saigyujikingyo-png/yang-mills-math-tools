# 298 独立核查　任意实测长度下的总变差

2026-12-30。只取 [Charge (2)–(9)](Charge.md) 的一组，沿用其给定原记录 \(O\) 的独立性。用 [Heat](Heat.md) 的热核归一化。以下条件期望都取六钉给出的版本，包括钉和为零的记录。记 \(\mu_t\) 为第 \(t\) 层单位方向的条件律，\(\mu=\mu_1*\cdots *\mu_q\)，\(d=(6\beta m)^{-1}\)，\(\tau=qd\)。概率之差的 TV 取其变差范数的一半。

## 结论

对 \(\beta\ge1,\ q,m\ge1\)，每个记录、每个 \(0<\tau\le T<\infty\) 都有
\[
 \boxed{\qquad c_T\bar\delta\ \le\
 {\rm TV}(\mu,k_\tau)\ \le\ C\bar\delta,\qquad
 c_T/\beta\ \le\ E\,{\rm TV}(\mu,k_\tau)\ \le\ C/\beta .\qquad} \tag{U1}
\]
两个上界对任意 \(\tau>0\) 成立。无需好记录或起码层数。后一对界对先给记录再平均的 TV 及先混合闭合方向再取 TV 同时成立。下界测试只依赖 \(\tau\)。这里的混合对象必须是右乘实际 \(R^{-1}\) 后的闭合方向。

因此小时间可以去掉 Heat (15) 的分数次幂，连加法项 \(1/q\) 也可去掉。单独 \(O(1/q)\) 却不普适。取 \((\beta,m,q)=(n,n^2,n^2)\) 与 \((n^2,1,n)\)，两者同有 \(\tau=1/(6n)\)，前者平均误差为 \(\Theta(1/n)\)，后者为 \(\Theta(1/n^2)\)。在第一列误差大于 \(1/q\) 的任意固定倍数，在第二列小于该尺度。这些例子只需相容的大周期。

## 1　单层的加权变差

省略层下标。将已知旋转纳入虚坐标，令 \(x_e=\sqrt{6\beta}\,s_e\Im Q_e\)，\(M_e=s_e\Re Q_e\)，
\[
 G=m^{-1/2}\sum_e x_e=X/\sqrt d,\qquad M=m^{-1}\sum_e M_e,\qquad
 \delta=E(1-M).
\]
若 \(s_e=0\) 取 \(x_e=M_e=0\)。沿每只球面的实坐标与第 \(j\) 虚坐标旋转，实坐标的导数为负第 \(j\) 虚坐标。Haar 分部后求和给出
\[
 E[G_j f(G,M)]= E[M\partial_j f(G,M)-dG_j\partial_M f(G,M)]. \tag{U2}
\]
确实单键对数密度的导数为 \(-\sqrt{6\beta}\,(x_e)_j\)，两只自变量的导数分别为 \(\sqrt{6\beta/m}\,M_e e_j\) 与 \(-(x_e)_j/(m\sqrt{6\beta})\)。用 \(f=G_j |G|^{2k-2}\) 及其乘 \(1-M\) 的版本，求和得
\[
 \begin{split}
 E|G|^{2k}&=(2k+1)E[M |G|^{2k-2}]\le(2k+1)!!,\\
 E[(1-M)|G|^{2k}]&=(2k+1)E[M(1-M)|G|^{2k-2}]+d E|G|^{2k}.
 \end{split}
\]
由 \(2(1-M_e)\ge |F_e|^2\) 与 Charge (6)，有
\[
 \delta_e\ge(1-\delta_e)/(4\beta),\quad
 \delta\ge 1/(4\beta+1),\quad d\le(5/6)\delta .
\]
故第二行左端至多 \(C_k\delta\)。这里允许 \(M<0\)，只用 \(M\le1\) 和 \(1-M\ge0\)。

设 \(N\) 为标准三维高斯。对径向光滑紧支撑测试 \(|h(r)|\le1+r^4\)，令 \(h_0=h-E h(|N|)\)，
\[
 w(r)=r^{-3}e^{r^2/2}\int_0^r h_0(u)u^2 e^{-u^2/2}\,du,\qquad V(x)=xw(|x|).
\]
原点取连续延拓。\(r\le1\) 直接估计，\(r>1\) 改为从 \(r\) 到无穷的负积分，给 \(|w(r)|(1+r^2)\le C(1+r^4)\)。于是
\(\operatorname{div}V-x\cdot V=h_0\)，\(|\operatorname{div}V|\le C(1+r^4)\)。由 U2，
\[
 |E h_0(|G|)|=|E[(1-M)\operatorname{div}V(G)]|\le C\delta .
\]
两律旋转不变，任意测试先作球面平均。用有限测度的光滑测试对偶，得到
\(\int(1+|x|^4)|d\mathcal L(G)-d\mathcal L(N)|\le C\delta\)。
这一步也处理原点原子。

推到单位方向后，角 \(\theta=\arctan(\sqrt d\,|G|)\le\sqrt d\,|G|\)。下面核对将高斯像换成热核的加权代价至多 \(Cd\)。以 \(x=\theta/\sqrt d\) 记角变量，标准高斯半径密度 \(a(x)=\sqrt{2/\pi}\,x^2 e^{-x^2/2}\)。高斯像密度为 \(a(y)y'\)，\(y=\tan(\sqrt d\,x)/\sqrt d\)，只在 \(\theta<\pi/2\) 有值。于 \(\theta\le\pi/4\) 有 \(0\le y-x\le Cdx^3,\ 0\le y'-1\le Cdx^2,\ y\le Cx\)，故与 \(a(x)\) 之差至多 \(Cd(x^4+x^6)e^{-x^2/2}\)。其余区间用 \(x\le y\) 的高斯尾。

由字符级数，对一维高斯周期和求导即得
\[
 k_s(\theta)=\sqrt{\pi/2}\,e^{s/2}s^{-3/2}
 \frac{\sum_{\ell\in\mathbb Z} u_\ell e^{-u_\ell^2/(2s)}}{\sin\theta},
 \qquad u_\ell=\theta+2\pi\ell . \tag{U3}
\]
系数可直接把周期高斯逐频积分核对。Haar 角密度为 \((2/\pi)\sin^2\theta\)。在 \(s=d\) 且改用 \(x\) 后，零像给 \(a(x)e^{d/2}\sin\theta/\theta\)，与 \(a(x)\) 的加权积分差为 \(O(d)\)。其余像满足 \(|u_\ell|\ge\pi,\ |\sin\theta|\le |u_\ell|\)，乘 \(1+x^4\) 后积分仍是 \(O(e^{-c/d})\)。由此对每层有
\[
 R_t=\mu_t-k_d,\qquad
 \int(1+\theta^4/d^2)\,|dR_t|\le C\delta_t. \tag{U4}
\]

## 2　把单层误差合成整段

对任意单位不变方向 \(D\) 有 \(\|D k_s\|_1\le C s^{-1/2}\)。确实 \(s\le1\) 时在 U3 求一次角导数，再乘 Haar 角体元，分子由
\[
 Cs^{-3/2}\sum_\ell |u_\ell|(2+u_\ell^2/s)e^{-u_\ell^2/(2s)}
\]
支配，积分即可。\(s\ge1\) 直接用非平凡字符的指数衰减。将 \(k_s\) 拆成两个 \(k_{s/2}\)，每个分配一次导数，得 \(\|D^2 k_s\|_1\le C/s\)。具体地，单位方向生成的平移点质量与中心热核卷积对易，在两份热核中间移过一只点质量的导数即可。由 \(R_t\) 总质量零且反演对称，将角 \(\pm\theta\) 的平移配对后取二阶余项。U4 给
\[
       \|R_t*k_s\|_{\rm var}\le C\delta_t\min(1,d/s).             \tag{U5}
\]

展开 \(\prod_t^*(k_d+R_t)\)。取 \(h\ge1\) 个误差项，余热时间为 \((q-h)d\)。若 \(h\le q/2\)，把余热均分成 \(h\) 份，各配一只 \(R_t\) 用 U5。若 \(h>q/2\)，每只直接用 U4。两种情形中，对应子集 \(S\) 的项都至多
\[
             (C h/q)^h\prod_{t\in S}\delta_t .
\]
中心性保证可重排。对所有 \(|S|=h\) 求和至多
\((C h/q)^h(q\bar\delta)^h/h!\le(C e\bar\delta)^h\)。
小 \(\bar\delta\) 求几何级数，其余用 TV 至多一。证得 U1 上界，原律平均用 Charge (6) 后的单面估计。这个合成步骤没有把 \(q\) 次单步变差直接相加。

## 3　下界及高表示

基本字符给出逐层同号的偏差。由 \(\cos\theta=(1+|X|^2)^{-1/2}\)，
\[
 b_{1t}-e^{-3d/2}\ge\tfrac32 d\delta_t-\tfrac98 d^2
                      \ge\tfrac9{16}d\delta_t.                     \tag{U6}
\]
对 \(\lambda=\lambda_j,\ j\ge1\)，余弦平均的二阶式为
\(\varphi_j=1-\lambda(1-\cos\theta)/3+O(\lambda^2\theta^4)\)，且 \(|1-\varphi_j|\le C\min(\lambda\theta^2,1)\)。用 U4 对有符号误差积分，得到
\[
 \begin{split}
 |b_{jt}-e^{-\lambda d/2}|&\le C\delta_t\min(\lambda d,1),\\
 b_{jt}-e^{-\lambda d/2}
   &=\tfrac{\lambda}{3}(b_{1t}-e^{-3d/2})+O(\lambda^2d^2\delta_t)
    \ \ge c\lambda d\delta_t\quad(\lambda d\le\eta)
 \end{split}                                                     \tag{U7}
\]
其中 \(\eta>0\) 是充分小的绝对常数。若 \(3\tau\le\eta\)，取最大 \(j\) 使 \(\lambda_j\tau\le\eta\)，则 \(\lambda_j\tau\ge\eta/3\)。各因子都是正数，乘积差至少 \(c e^{-\lambda_j\tau/2}\lambda_j\tau\bar\delta\)。若 \(3\tau>\eta\)，直接由 U6 取 \(j=1\)，下界为 \(c e^{-3\tau/2}\tau\bar\delta\)。两种测试绝对值都至多一，证得 U1 下界。测试与记录无关，故先混合仍有此下界。对固定 \(j\) 的估计在 \(\tau\to0\) 会损失一个 \(\tau\)，这里必须让最高权增长。

在 Heat (14) 的假设下，还能把其右端改为 \(C_{r,T}\bar\delta\)。低频在 Heat (19) 直接用 U7 第一式，得到 \(C e^{-c\lambda\tau}\lambda\tau\bar\delta\)。高频同样作乘积差的逐项替换。除所换层外留 \(r+4\) 个好层用 Heat (18) 或理想热系数的同一上界，余下好层用 (17) 或理想热系数，求和上端为 \(C_r q\bar\delta e^{-cq}d^{-(3+r)/2}\)。缩放后 \(q^{1+(3+r)/2}e^{-cq}\) 有界。这一密度推论仍需足够的好层，U1 不需要。

## 4　适用边界与反查

* 单层单键 \(q=m=1,\ s_e>0\) 时，角 \(\theta=\arctan(s_e\sin\phi)\) 在 \(\phi=\pi/2\) 处有非退化极大值。此处原角密度严格正，像角密度在 \(\arctan s_e\) 左侧按距离的负二分之一次幂发散，Haar 角密度在该点非零。故即使钉极好，像密度仍不在 \(L^2\)，不可能把任意 \(q\) 的 TV 结论直接当成高阶密度界。
* 全记录平均的反向 KL 可以为无穷。取三条空间周期为四的倍数，空间键全为一，未选时间键取 \(\mathbf i^{x_1+x_2+x_3}\)，\(\mathbf i\) 为单位纯虚四元数。每个选点的两侧邻居按轴抵消，故所有 \(s_e=0\)。在此记录的开邻域可令所有 \(s_e<1/(2q)\)，有限 Wilson 律给该邻域正概率。于是总角小于 \(1/2\)，热核却在外部有正质量。此例可任取相容 \(q,m\)，包括正紧热时间。好记录上的反向熵结论不受影响。
* U1 给 [Gap (22)](Gap.md) 的两只独立条件方向在全部热时间上的 \(O(1/\beta)\) 有界 Borel 测试误差。共用同一层随机力的两只方向并不条件独立。U1 也未去除多项式版的随机模长，或控制增长组数的联合信息。独立原纵线的消色仍取决于 \(L/\beta\)，共同接路仍只计实测层数。宽度 \(m\) 与采样计划可调，不能由这条概率界推出中性传递矩阵的质量隙。
* 根目录中的原复算入口为 `python3 -IB math_tools/handoffs/2026-12-15/physical-charge298/first.py`。原脚本检查有限代数，本页 U1 至 U7 是纸面证明。
