# 常模动能和零空间频率的归一

沿用 [SLICE](SLICE.md) 的 \(x,e,c,R_0\)，\(r_x=\max_j |x_j|\)，
\(U\) 表示带 (S2) 端点的时间前移，\(\nabla=U-I\)。
\(U\) 在欧氏时间序列上是正交算子，在 \(e,c\) 上各用相应三分量。
以下 \(m(U)\) 由 \(e^{iv}\mapsto m(v)\) 作函数演算。

## 1　为什么动能误差是二次

在零空间频率，按空间方向的独立翻转和置换，\(M\) 在电、磁两组三面上分别为
\(m(v)I_3,\ b_0(v)I_3\)，交叉块为零。具体说，翻转第 \(i\) 个空间方向时，
第 \(i\) 个电面变号，磁面则在含 \(i\) 时变号，空间平移相位均为一。
六个符号特征互异。各组三面的置换使相应三个对角相同。
实系数和 Hermite 性给出实偶的 \(m,b_0\)，有
\[
     m(0)=b_0(0)=1,\quad y^{-C}\le m,b_0\le y^C,\quad
     |\partial^j m|+|\partial^j b_0|\le y^{C_j}.
\]
截断误差可如 [FAR §3](FAR.md) 改正零点，所有改动在 (S4) 及下述行列式上均为 \(o(1)\)。
普通 Wilson 中两者都是一。

在全部常值背景有
\[
 \left|S^{-1}\|R_0(x)\|^2
               -\langle e,m(U)e\rangle-\|c\|^2\right|
  \le \mathcal P\big(r_x^2\|e\|^2+
                      r_x\|e\|\,\|c\|+r_x\|c\|^2\big).             \tag{Q1}
\]
范数对时间求平方和。先将 \(R_0\) 的每个实际字按空间常值逐步读取，
保留时间的原次序和 (S2) 的延拓。每个电面在某个时刻 \(l\) 处是
\(\exp(\pm x_{i,l})\exp(\mp x_{i,l+1})\) 或逆向、换首点的等价式。
取弦差或颜色都在两时刻相等时恒为零，故用积分微分可写成光滑矩阵乘 \(e_{i,l}\)。
搬运行字后仍如此，常数项、一阶项和二阶余项合起来的电槽贡献为
\[
       L_e e + B(x,e)+O_2(\mathcal P r_x^2\|e\|),\qquad
       \|B(x,e)\|\le\mathcal P r_x\|e\| .
\]
这里 \(B\) 双线性，\(O_2\) 控制时间和行标号的平方和范数，已除去空间重复的 \(\sqrt S\)。
各步等距，导数至多损失字长平方。磁槽贡献相应为
\(L_c c+O_2(\mathcal P r_x\|c\|)\)，用空间小指数交换子的带括号余式，
不要求 \(|c|\) 与 \(|x|^2\) 可比。\(L_e,L_c\) 是零背景直接项和行的线性搬运。

对全部带符号通道，**同时翻转三个空间方向**保和。
在空间常值场，翻转使 \(x\) 变成 \(-x\)，剩下的 \(f_i^{\pm1}\) 只在绕行边出现，
对所有颜色作用恒等，并在合同小面中抵消。即使用非零 \(b\)，覆盖线上仍按 (S2)
读同一个时间延拓，因为只在空间常值上作此运算。
因此 \(\|R_0(x)\|^2=\|R_0(-x)\|^2\)。在二者的平均里，
\(L_e e\) 与 \(B(x,e)\)、\(L_c c\) 的交叉项均消去。
剩下的两个平方是 \(\langle e,m(U)e\rangle\) 和
\(\langle c,b_0(U)c\rangle\)。因 \(b_0\) 偶且 \(b_0(0)=1\)，
\[
 |\langle c,(b_0(U)-I)c\rangle|\le y^C\|\nabla c\|^2
                    \le C y^C r_x^2\|e\|^2 .
\]
合并余项即得 (Q1)。这一消去若只按 \(O(r_x\|e\|^2)\) 估计，
乘上 \(\beta S\) 后在主尺度甚至未必趋零。

## 2　时间卷积的换元

置
\[
  Q_j=\delta^{-1}x_j,\qquad w=m(U)^{1/2}Q,\qquad
  R=\max_j |w_j|,\qquad
  {\cal V}_\delta(w)=\tfrac{V_s\delta}{2}\sum_{j=0}^{T-1}|C(w_j)|^2 .
\]
则
\[
 \tfrac{\beta S}{2}\langle e,m(U)e\rangle
        =\tfrac{V_s}{2\delta}\sum_j|\nabla w_j|^2,\qquad
 \tfrac{\beta S}{2}\|c\|^2={\cal V}_\delta(Q).
\]
这里用 \(\beta S\delta^3=V_s\)。令 \(N(U)=m(U)^{-1/2}\)。
\(m^{\pm1/2}\) 的 Fourier 系数各固定阶绝对矩为 \(y^{O(1)}\)，
由椭圆性和分部积分直接得到。扭转延拓是等距，故
\[
 \|Q\|_\infty\le y^C R,\qquad
 \|Q-w\|_2\le y^C\|\nabla w\|_2,\qquad
 \|\nabla Q\|_\infty\le y^C\|\nabla w\|_\infty .                   \tag{Q2}
\]
第二式用 \(N(1)=1\)，即 \(v=0\) 的函数值，逐个移位作望远镜。
由 (S4) 和 \(r_x\le\mathcal P\beta^{-\gamma}\)，
\[
        R\le\mathcal P\beta^{1/3-\gamma},\qquad
        \sum_j|\nabla w_j|^2\le\mathcal P,\qquad r_x\le\delta y^C R .
                                                                    \tag{Q3}
\]
在此范围，令 \(\eta=\beta^{-\gamma/4}\)。
由 (Q2) 和李括号的双线性，
\[
 |{\cal V}_\delta(Q)-{\cal V}_\delta(w)|
   \le \eta{\cal V}_\delta(w)+
          \mathcal P\eta^{-1}\delta R^2\sum_j|\nabla w_j|^2.
\]
(Q1) 的混合项乘 \(\beta S\) 后同样夹在
\(\eta\beta S\|c\|^2+\mathcal P\eta^{-1}T r_x^2\) 内。
所有这些非势能余项，以及 (S3)、(S6) 的 \(x\) 误差，可以用
\(\mathcal P\eta^{-1}(\delta R+\delta R^2)\) 控制，
由 (Q3) 至多 \(o(1)+\beta^{-\gamma/2}R\)。
故扣除快变量时的均匀 \(L^1\) 小量后，慢权为
\[
   \exp\!\left[-\frac{V_s}{2\delta}\sum_j|\nabla w_j|^2
                -{\cal V}_\delta(w)+E\right],\qquad
   |E|\le o(1)+C\eta{\cal V}_\delta(w)+\beta^{-\gamma/2}R .          \tag{Q4}
\]
上端只在 (Q3) 范围使用，下端保留 (S4) 和原截断。
(Q4) 没有把增长势能的相对误差当成一致的指数小量。

## 3　原点的标量

SLICE §4 末的慢变量底经换元后为
\[
       \prod_j (S\beta/(2\pi))^{d/2}\,dx_j
           = \det(m(U))^{-1/2}\prod_j (V_s/(2\pi\delta))^{d/2}\,dw_j .
\]
\(m(U)\) 的行列式取三方向和全部颜色。
对每个 \(\operatorname{Ad} k\) 角做时间 Fourier 求和，
\[
 -\tfrac12\log\det m(U)=-\tfrac{3DT}{2}\int\log m(v)\frac{dv}{2\pi}+o(1).
\]
在零空间频率，
\[
 f_M(0,v)=-\log|e^{iv}-1|^2-\tfrac32\log m(v) .
\]
第一项的积分为零，所以 Jacobian 恰补 (M3) 的 \(k=0\) 项。
行列式没有删去时间零模。\(m(0)=1\) 确保该模的换元合法。
剩下的是 \(w_T=\operatorname{Ad}k\,w_0\) 的自由热核链乘
\(\exp(-{\cal V}_\delta+E)\)，再对 \(k\) 作 \(K_f\) 的概率平均。
[下一页](LIMIT.md) 在保留所有交换谷的情况下控制此链。
