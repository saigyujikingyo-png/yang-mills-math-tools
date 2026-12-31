# 在真实规变轨道上把两次导数全部保留

接 [ROTATION](ROTATION.md) 及[第 93 轮 (G71)](../../2026-12-13/physical-gauge93/CURVATURE.md)。
用四维有限原格。选一个内点集 \(\Omega\)，只在这些点作规变，外点钉住，
每个连通分支均接到外点。边变量仍按**整个**原 Wilson 概率分布，
包括钉点之间的边。这里钉住的是规变参数。
写 \(d=d_U,\ H=d^*d,\ G=H^{-1},\ P=dGd^*,\ Q=I-P\)。
轨道体积相对于固定点积 Haar 元的密度为 \(h=\sqrt{\det H}\)，
因为规变作用等距且有钉时自由。
此处 \(H\) 与上一页的测试矩阵意义不同。

## 1　非梯度方向也可计算的恒等式

沿原各边测地线 \(U_e(t)=\exp(tX_e)U_e\)，用右平凡化
\(X_e=\dot U_e U_e^{-1}\)。对任意 \(X\) 定义
\[
 (M_X F)_e={1\over2}[X_e,F_x+T_e F_y],\quad
 C_X={d^*M_X+M_X^* d\over2},\quad
 \begin{cases}
 A(X)=\|M_XG^{1/2}\|_{\rm HS}^2,\\
 R(X)=\frac14\sum_e\|\operatorname{ad}_{X_e}d_e G^{1/2}\|_{\rm HS}^2,\\
 B(X)=\|G^{1/2}C_XG^{1/2}\|_{\rm HS}^2.
 \end{cases}
\]
每边 \(d_e\) 表示 \(d\) 的该块行。精确有
\[
 \boxed{\quad
   C_X=\tfrac12 H'(0),\qquad (\log h)''(0)=A(X)-R(X)-2B(X).
 \quad}                                                           \tag{35}
\]
证明沿测地线作平行移动后的 \(d_e(t)F\) 是
\(e^{t\operatorname{ad}_{X_e}/2}T_eF_y-e^{-t\operatorname{ad}_{X_e}/2}F_x\)。
因此一阶导为 \(M_X\)，二阶为
\(\operatorname{ad}_{X_e}^2 d_e/4\)。代 \(\frac12\log\det H\) 的二阶导公式即可。
所有式子均按微分处固定 \(X\) 计算，包含所有边的交叉。
还可把 \(A-R\) 写成逐边局部方向的显式式子
\[
 A(X)-R(X)=
 \sum_{e=(x,y)}\operatorname{tr}
  [\operatorname{ad}_{X_e}^*\operatorname{ad}_{X_e} T_eG(y,x)].
\]
这里把 \(G\) 含钉点的块置零。\(B\) 保留双路径上的插入。
故从全谱只取 \(A\)、或从路径上只取有符号差中的正项，都不能算完 (35)。

## 2　对同一规范不变量的精确费用

若 \(X\) 水平即 \(d^*X=0\)，则 \(d^*M_X=M_X^*d\)。
确实两个双线性配对的差由 \(\sum_e\langle X_e,d[F,F']_e\rangle\)
给出，整体符号无关。于是
\(B(X)=\|P M_X G^{1/2}\|_{\rm HS}^2\le A(X)\)。
若 \(X=\nabla f\) 且 \(f\) 规变不变，梯度沿轨道等变。
沿 \(dF\) 普通导数是 \(-[F_x,X_e]\)，
扣右平凡化的联络项 \([dF(e),X_e]/2\) 后恰为 \(M_XF\)。
令 \(L_f=\operatorname{Hess} f\)，就有 \(L_f d=M_X\)。
按 \(P,Q\) 取四块，垂直部分的完整代价为
\[
 \begin{split}
 \|L_f\|_{\rm HS}^2-\|QL_fQ\|_{\rm HS}^2
    &=2A(X)-B(X)\\
    &=3\|Q M_X G^{1/2}\|_{\rm HS}^2-R(X)-(\log h)''(0).
 \end{split}                                                       \tag{36}
\]
该项位于 \(A(X)\) 与 \(2A(X)\) 之间，无需曲率小。
若 \(D=4\) 且群为单群，\(B_{\rm br}B_{\rm br}^*=\kappa I\)，
\(B_{\rm br}\) 为上一页的括号，则
\[
 A(X)\ge{\kappa\over32}\sum_{e:\,x,y\in\Omega}|X_e|^2,\qquad
 A(X)\le\kappa\max_{z\in\Omega}\|G(z,z)\|_{\rm op}\sum_e |X_e|^2 .
\]
前者用 \(H\le16I\)，每个内边有两根不同顶点。
后者把交叉用 Cauchy 夹住。对不绕回的开盒，内点及其内边嵌入
\(\mathbb Z^4\)，外边按零延拓计，路径展开给 \(G(x,x)\le g_4I\)，
因此此时可把上界中的最大值换成 \(g_4\)。任意有钉的周期域无此替换。
对于 \(U(1)^3\) 整个 (35)、(36) 中的轨道修正逐场为零。
中心的连续部分也按零处理。

## 3　临界的有符号余量

回到完整四维原格。记 \(S=\sum_p(1-p(U_{\partial p}))\)，
\(\mu\propto e^{-\beta S}\)，\(\mathscr L=\nabla_\mu^*\nabla\)。
对任一光滑的规范不变实 \(f\)，带权 Bochner 式是
\[
 \boxed{\displaystyle
 E_\mu|\mathscr L f|^2=
 E_\mu\left[\|Q L_f Q\|_{\rm HS}^2+2A(X)-B(X)
       +\operatorname{Ric}(X,X)+\beta\,\operatorname{Hess} S(X,X)\right].} \tag{37}
\]
这里 \(\operatorname{Ric}=\kappa I/4\) 对单群按每边相加。
原作用包含全部时间面及空间面。若 \(\mathscr L f=\lambda f\)，
右边除以 \(E_\mu\|X\|^2\) 恰得 \(\lambda\)。
所以对序列 \(\lambda=o(1)\)，磁、电合计的带权 Hessian 必须支付
水平二阶项、(36) 及 Ricci 的全部抵消。
给任一条场上测地线，单面二阶恰为
\(\|\dot U_p\|^2+\langle U_p-I,\ddot U_p\rangle\)，后半有符号，
没有使用面各自独立或 Hessian 非负。

(35) 验证了一个可能误判的符号。把轨道体积并入水平密度时，
势是 \(\beta S-\log h\)，且还有水平 Ricci 的修正。
单单证明 \((\log h)''>0\) 无法下控 (37)。
第 93 轮所需的是在原提取上排除足够多近零方向；目前没有由 (37)
独立排除这些方向。

## 4　将上游负方向直接放在商空间

在基本 \(SU(2)\) 上令 \(\beta=(c+o(1))\log(1/a)\)，
\(c=11/(3\pi^2)\)，四个物理周期固定。
由[第 92 轮 (N29)–(N30)](../../2026-12-13/physical-nonabelian92/NEGATIVE.md)
的同一批互不共面支撑函数，任给 \(0<\zeta<4-5.31c\)，
以趋一概率存在至少 \(\lfloor a^{-\zeta}\rfloor\) 维水平子空间，
每个方向满足
\[
 \operatorname{Ric}(X,X)+2A(X)-B(X)+\beta\operatorname{Hess}S(X,X)
        \le -\tfrac12\delta\beta\|X\|^2 .                            \tag{37a}
\]
确实原负 \(\Gamma_2\) 结论含完整 \(\|L_f\|^2\)，由 (36)
只须丢掉非负的水平二阶项。在正规轨道上此式左边就是水平商度量的
Ricci 加水平势 \(\beta S-\log h\) 的 Hessian。
可直接对商和全空间的 Bochner 公式相减得到这一点。规变不变函数的梯度水平，
投影 \(Q L_f Q\) 即商 Hessian，这是对水平提升的向量场使用 Koszul 公式所得。
散度由按轨道积分变换，商体积须带 \(h\)，见 [SEWING (54)](SEWING.md)。
只有点态不等式 (37a) 时不需要使用商流形全局坐标。
因此即使把轨道修正按精确值加上，也没有高概率逐场统一正曲率。
成功子空间仍按场选择，其维数相对全体积可消失；
不能从该反例推出积分谱隙为零。
