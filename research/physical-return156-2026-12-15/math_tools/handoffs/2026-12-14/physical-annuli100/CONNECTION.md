# 两处依场速度的水平联络与原作用 Hessian

用 [BUFFER](BUFFER.md) 两组活动区 \(A,B'\) 及接触点间距 \(d_0\ge1\)。
为免与坏盒费用 \(B\) 混淆，第二组活动区写成 \(B'\)。
写 \(I_A,I_{B'}\) 为各自内部及与缓冲场相接的边。
两个集合不共面。只在固定布局上求导，可在所有允许布局同时取界。
本页不要求原场投影过的向量仍有紧支撑。
\(V\) 是全图顶点数，\(\ell=\lceil\sqrt\beta\rceil\)。
假定每个活动分支都接到 \(S\) 或一处规变钉点。
\(\omega=Gd^*,\ P=d\omega,\ Q=I-P\) 均为**真实**矩阵，未使用修补的矩阵定义投影。

## 1　一个带坏集矩界的共同上包

沿用 [BUFFER 第 2 节](BUFFER.md) 的 \(\theta_J\)。
记
\[
 \vartheta=\min_J\theta_J,\qquad \Lambda=C(1+\beta)V^2,\qquad
 L=\Lambda\vartheta^{-2},\qquad
 u=e^{-c d_0/\ell}+\mathbf1_{\vartheta<1}.
\]
若无有限连接路径，指数项取零。常数 \(c>0\) 可适当减小。
对每个固定 \(p\ge1,\ j\ge0\)，
\[
 \|L^j u\|_{L^p}\le
 C_{p,j}\Lambda^j\left(e^{-c d_0/\ell}
                   +(|S|e^{-c_{p,j}\beta^2})^{1/p}\right).                \tag{13}
\]
因为 \(\Pr(\vartheta<1/t)\le |S|e^{-c\beta^2} t^{-c\beta^2}\) 于 \(t\ge1\)，
直接积分坏集上的负矩即可。对所有布局有
\[
  \|G\|\le L,\qquad \|d\|\le C,\quad \|P\|,\|Q\|\le1,\quad
              \|\omega\|\le\sqrt L .
\]
首项由 \(H\succeq a_*\vartheta^2 I_S\)，再将每一活动点沿最短路接到 \(S\)
或钉点，路径至多 \(V\) 步，逐点反三角后求和至多
\(2V\|v\|_S^2+2V^2\|dv\|^2\)。末项是 \(\omega\omega^*=G\)。
此处容许活动区内部沿近乎平坦联络有很低的根。

取 \(A^+=A\cup C_A,\ B^+=B'\cup C_{B'}\)。由同一上包，算子范数满足
\[
 \begin{split}
 \|\mathbf1_{B^+}G\mathbf1_{A^+}\|&\le C L u,\\
 \|\mathbf1_{B^+}\omega\mathbf1_{I_A}\|&\le C\sqrt L\,u,\\
 \|\mathbf1_{I_{B'}}P\mathbf1_{I_A}\|
       =\|\mathbf1_{I_{B'}}Q\mathbf1_{I_A}\|&\le C u .                 \tag{14}
 \end{split}
\]
对 \(\vartheta<1\) 直接用全局范数。以下在 \(\vartheta=1\)，
修补矩阵 \(R=0\)。取 [BUFFER (6)](BUFFER.md) 同一权
\(\phi=e^{cf/\ell},\psi=e^{c(d_0-f)/\ell}\)，
\(f=0\) 于 \(A^+\)，\(f=d_0\) 于 \(B^+\)，
缓冲内 Lipschitz 常数一。无穷距离可先任意截平再增大。
给 \(a\) 支于 \(A^+\)，\(z=Ga\)，则
\(\langle \phi^2z,H z\rangle=\langle z,a\rangle\)。
前述吸收给
\(E(\phi z)\le2E(z)\le2L\|a\|^2\)，\(E(v)=\|dv\|^2\)，得第一式。
对 \(X\) 支于 \(I_A\)，令 \(z=\omega X\)，
则 \(a=d^*X\) 仍支于 \(A^+\)，\(E(z)=\|PX\|^2\le\|X\|^2\)。
乘积差分给更有用的一组界
\[
  \|\phi z\|\le C\sqrt L\,\|X\|,\qquad
  \|\phi_{\rm tail} P X\|+\|\phi_{\rm tail} Q X\|\le C\|X\| .              \tag{15}
\]
对于 \(I_{B'}\) 上的 \(Y\)，用 \(\psi\) 得同式。故 (14) 成立。
所有边的邻点权比有固定上端，且 \(\phi\psi=e^{cd_0/\ell}\)。

这也给同一位置看远端改动的响应。
例如只改 \(B'\)，相同标签下的 \(H'-H\) 两端支于 \(B^+\)，则
\[
   \|\mathbf1_{A^+}(G'-G)\mathbf1_{A^+}\|\le C L^2 u^2
\]
由 \(G'-G=G'(H-H')G\) 及两次 (14)。
夹上未改的局部 \(d,d^*\) 给同端的 \(P,Q\) 或 \(\omega\) 响应。
对 \(B'\) 支持的单位微分也成立，因为
\(DG[Y]=-G\,DH[Y]\,G\)，\(\|DH[Y]\|\le C\|Y\|\)。
若同一表达式还有一个从 \(A\) 到 \(B'\) 的输入输出，
只保证一次跨带因子。

## 2　商联络不需要独立方向

取光滑等变实向量场 \(X,Y\)，分别只读取本组及 \(S\)，取值支于
\(I_A,I_{B'}\)。可依赖原场任意剧烈，要求一次导数存在。
其商投影写作 \(\bar X,\bar Y\)，水平提升 \(X^h=QX,\ Y^h=QY\)。
写 \(M_X F(e)=[X_e,F_x+T_eF_y]/2\)，\(T_e=\operatorname{Ad}U_e\)。
由右平凡化联络，对固定 \(F\) 有
\(\nabla_X (dF)=M_XF\)，
对等变向量场 \(Z\) 有 \(\nabla_{dF} Z=M_ZF\)。
第二式只用沿轨道的等变性，不要求 \(Z\) 是梯度。
在微分处取 \(F=\omega X\) 时是按该点取方向。

因为 \(\nabla_X Y=0\)，
\[
 \begin{split}
   (\bar\nabla_{\bar X}\bar Y)^h
      &=Q\nabla_{QX}(QY)\\
      &=-Q M_X\,\omega Y-Q M_{QY}\,\omega X .                       \tag{16}
 \end{split}
\]
第一行是 Riemannian 下沉联络，可对三个等变水平提升写 Koszul 式验证。
在 \(\nabla_X(Y-d\omega Y)\) 中，
\(d\,D_X(\omega Y)\) 被外层 \(Q\) 精确投掉。
对 \(\nabla_{d\omega X}(QY)\) 用前段第二式。
因此 (16) 没把原场依赖的投影冻结。
特别地，对任意满足上述局部条件的速度同时有
\[
 \boxed{\quad \|\bar\nabla_{\bar X}\bar Y\|
       \le C\sqrt L\, u\,\|X\|\|Y\| .\quad}                             \tag{17}
\]
第一项用 (14)，第二项在好事件利用
\(\phi\psi=e^{c d_0/\ell}\)，将 \(QY\) 配 \(\psi_{\rm tail}\)，
\(\omega X\) 的两个端点配 \(\phi\)，按 (15) 再用
\(\|v\|_\infty\le\|v\|_2\)。坏事件直接用无权式。
此处右端计原场上选定的局部提升大小，
没有用可能小得多的 \(\|QX\|\|QY\|\) 替换。

还可测主丛联络的曲率。在两根水平向量上，
联络一形式的括号项为零，取使 \(\omega(dF)=F\) 的约定，
\[
 d_{\rm conf}\omega(X^h,Y^h)
            =G\big(M_{X^h}^*Y^h-M_{Y^h}^*X^h\big),\qquad
 \|d_{\rm conf}\omega(X^h,Y^h)\|\le C L u\,\|X\|\|Y\| .               \tag{18}
\]
微分 \(Gd^*\) 时 \(DG\) 乘的是 \(d^*X^h,d^*Y^h\)，均为零。
余项按无挠性反对称化，\(M^*\) 是沿每边把括号送回两端的局部算子，
再用 (15)。若把主丛基本向量取作 \(-dF\)，联络一形式和此处外微分均反号。

## 3　原 Wilson 权的两次导数

写 \(S_{\rm W}\) 为未乘 \(\beta\) 的原作用。
记 \(\mathcal V=\beta S_{\rm W}-\log h\)，在商上使用。
对上述两组不共面速度有 \(XY S_{\rm W}=0\)，
\[
 XY\log h=-\tfrac12\operatorname{Tr}\big(G H_X' G H_Y'\big),\qquad
 |XY\log h|\le C V L^2 u^2\|X\|\|Y\| .                              \tag{19}
\]
\(H_{XY}''=0\) 因各边分开，系数的交叉导数也为零。
\(H'_X,H'_Y\) 的行列支于各自的 \(A^+,B^+\)，由 (14) 得两次跨带因子。
\(\|\nabla S_{\rm W}\|\le C\sqrt V\) 由每边面数与固定表示紧性，
\(\|\nabla\log h\|\le C V L\) 由迹公式，故
\[
 \boxed{\quad
 |\operatorname{Hess}_{\bar M}\mathcal V(\bar X,\bar Y)|
 \le C\big\{ V L^2 u^2+(\beta\sqrt V+V L)\sqrt L\,u\big\}\|X\|\|Y\| .
 \quad}                                                             \tag{20}
\]
确实 \(\bar X \bar Y\mathcal V=XY\mathcal V\)，随后须扣去
\(d\mathcal V[\bar\nabla_{\bar X}\bar Y]\)，用 (17)。
同样的分别估计适用于 \(\beta S_{\rm W}\) 和 \(\log h\)。
若只问含体积的散度，远端导数已在
[QUOTIENT (12)](QUOTIENT.md) 精确抵消。

按 (13)，在每个固定形状、两个改动区相隔正物理长度、
\(\beta\asymp\log(1/a)\) 的原格上，以上所有跨带系数的任意固定阶
\(L^p\) 范数均为 \(o(a^N)\)，任意固定 \(N>0\)。
这是先固定形状再细化。共同上包允许依场选局部速度，
但若另外乘无界的依场权，仍须有相应矩控制。
它约束几何交叉，不能把同一缓冲区上两个单区作用比值的统计协方差设成零。

