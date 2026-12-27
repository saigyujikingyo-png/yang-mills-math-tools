# 未投影转移的局部非零规范荷首根

本页将 [第 89 轮 CHARGE (G1)–(G3)](../../2026-12-13/physical-real89/CHARGE.md)
在基本 \(SU(2)\) 上细化。设 \(B\) 为原时间规转移，未做 Gauss 投影，
\(P\) 是全空间顶点规变的正交平均，\(T=BP\)，\(\lambda=\|T\|=\|B\|\)。
最后一个等号也由 \(B\) 的严格正核和规变对称得到。
定义格步能量
\[
 E_{\rm loc}=-\log\frac{\|B(I-P)\|}{\lambda}.
\]
当 \(\beta\) 与三空间周期均趋无穷，任意相对速度，
\[
 \boxed{\quad \beta E_{\rm loc}\ \longrightarrow\ 1/2 .\quad}       \tag{45}
\]
并且可取 \(\delta=1/72\)，充分大 \(\beta\) 和空间周期下，所有局部非零规范荷型中，
\(\beta E\le1/2+\delta\) 只能是**一对最近邻基本荷**。没有给该型内第二根的分离。

## 1　逐型及逐核上端

以非负整数表 \(\mathbf m\) 记各顶点表示，维数 \(d_{\mathbf m}=\prod_i(m_i+1)\)。
沿用 [DIFFUSION §5](DIFFUSION.md)，令
\[
 \alpha_j=\operatorname{arsinh}((2j+1)/(12\beta)),\qquad
 A_m=\sum_{j=1}^m\alpha_j,\qquad
 b(\mathbf m)=\max_{S\ {\rm 独立集}}\sum_{i\in S} A_{m_i}.
\]
给定整片历史，单步只保留 \(S\) 上各时间键，其余给定。
独立集内无两点相邻，单点核独立，故该型条件 Fourier 范数至多 \(e^{-b(\mathbf m)}\)。
由 [第 89 轮逐型迹公式](../../2026-12-13/physical-real89/CHARGE.md)，
或将每根时间柱总积作为最后变量，再逐片用之前的积换规，
\[
 \frac{\operatorname{Tr}P_{\mathbf m}B^n}{\operatorname{Tr}T^n}
   =d_{\mathbf m}E_{\rm W}\overline{\chi_{\mathbf m}(\mathbf U)}
   \le d_{\mathbf m}^2 e^{-nb(\mathbf m)} .                         \tag{46}
\]
\(P_{\mathbf m}\) 为该型投影，\(\mathbf U\) 为整圈时间柱积。
故本型每个格步能量至少 \(b(\mathbf m)\)，在固定格先取 \(n\to\infty\)。
\(\sum m_i\) 为奇数时型为空，因为所有顶点共同取 \(-1\) 不改变空间链。

另有开带逐核版本。空间用 \(p\) 色合法顶点染色，贪心可用 7 色，全偶可用 2 色。
则 \(b(\mathbf m)\ge\alpha_1\sum m_i/p\)。
对给定全部空间片历史，\(k\) 柱积的联合密度满足
\[
 \|p_{\mathcal X}-1\|_\infty\le
       \left(\frac{1+u}{(1-u)^3}\right)^k-1,\qquad
                         u=\exp(-\alpha_1\ell/p).                  \tag{47}
\]
这是把 (46) 前的条件 Fourier 上端按
\(\sum_{m\ge0}(m+1)^2u^m=(1+u)/(1-u)^3\) 逐点求和。
给定两端后积分掉中间空间片，取全部 \(k=|\Lambda|\) 根柱，
同一上端适用于 \(\sup_{X,Y,g}|B^\ell(X,Y^g)/T^\ell(X,Y)-1|\)。
确实每步原电核为 \(B(X_j,X_{j+1}^{q_j})\)，用此前的柱积逐片换规，
固定总积 \(g\) 后只剩 \(B^\ell(X,Y^g)\)，积分总积给分母。
正核连续，故为逐点上端。

## 2　只剩两点或四点

若任一点 \(m_i\ge2\)，\(\beta b(\mathbf m)\ge\beta(\alpha_1+\alpha_2)\to2/3\)。
其余只需考虑偶数个基本荷。六个或以上的基本荷中，任选六个点。
充分大格上它们的诱导图无奇圈，因为长度至多六的圈不绕回，整数立方格二分。
故至少三个点独立，\(\beta b(\mathbf m)\ge3\beta\alpha_1\to3/4\)。

若仅有两基本荷，\(SU(2)\) 基本与共轭等价，(46) 中期望正好是
[STATIC (30)](STATIC.md) 的真迹比。故该型首能量为 \(V_\beta(x,y)\)。
最近邻由 (29) 给 \(1/2\) 的首项。其余点对有严格分离。
在无限格以单位向量 \(f=(\delta_x-\delta_y)/\sqrt2\) 取自由 Laplace 谱分布。
非邻点对的谱变量 \(u\) 均值为 6，方差是邻接算子作用于 \(f\) 后的模方，
即 6 减两点共同邻点数，至少 4。由
\[
  1/u=1/6-(u-6)/36+(u-6)^2/(36u),\qquad 0<u\le12,
\]
得 \(3[g_3-g(x-y)]\ge 3(1/6+4/432)=19/36\)。
发散距离用同一计算的单个 \(\delta_x\) 版本，方差为 6，故 \(3g_3\ge13/24\)。

## 3　四基本荷留下的严格余量

取任意四点序列，按子列分固定相对位移的簇，异簇距离趋无穷。
每簇选固定盒，互不接触。沿 [STATIC (31)–(33)](STATIC.md) 原证明，
只把 \(\mathcal U(q)\) 改为四基本表示的张量积。
对 \(H_D\otimes I_3\) 正交归一基求输出导数的平方和，
在各簇的树路标架下，所得矩阵除 \(\epsilon^2\) 为
\[
                   -\sum_{i,k,a} G_D(x_i,x_k)T_{i,a}T_{k,a}.
\]
这里 \(T_{i,a}\) 为各因子虚单位导数。局部标架的转动可由各因子各自酉共轭消去。
以该矩阵最小本征值代替 (32) 的 \(c_D\)，
仍由整圆指数矩、(46) 首个等号和 \(n\to\infty\) 得同样下界 (33)。
先取 \(\beta\to\infty\)，再放大盒，得本型 \(\beta E\) 下极限至少
\[
 \tfrac12\lambda_{\min}\!\left(-\sum_{i,k,a} G_{ik}T_{i,a}T_{k,a}\right)
                           \ \ge\ 6\lambda_{\min}(G)\ \ge\ 2/3,
\]
\(G\) 是各簇自由核直和。对每簇至多四点上支撑的任意单位向量，
自由 Laplace 谱均值至多 \(6+3=9\)，因诱导图最大度至多 3。
对倒数用 Jensen，得 \(G\succeq I/9\)。
上一步用了每个基本因子 \(-\sum_a T_{i,a}^2=3I\)。
若其它非零荷型的 \(\beta E\) 下极限小于 \(19/36\)，抽反例列再作上述分簇即矛盾。
这证明 (45) 及分离。

(45) 确定了被投影消去的**局部非零规范荷**的最低能量首项。
全局中心电通量扇区仍可满足局部 Gauss 约束，完全留在 \(P\) 内。
本页不限制 \(BP\) 内相对首根的第一正能量。
