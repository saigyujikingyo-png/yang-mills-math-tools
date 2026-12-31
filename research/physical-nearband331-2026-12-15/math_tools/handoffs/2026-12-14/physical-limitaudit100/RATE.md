# 伴随表示在过渡体积的变分率

本页与 [RATEUP](RATEUP.md)、[RATEDOWN](RATEDOWN.md) 合用，
细化 [RARE (R2)](RARE.md)。限于紧连通群的单李代数伴随表示，
度量与 [NEUMANN](NEUMANN.md) 相同。特别是 \(C_R=c_R I\)，记 \(m=3g_4 c_R\)。
以 \(E=a/\beta\) 测能量。这里 \(a\) 是无量纲能量，绝非物理格距。

取闭正 Weyl 室 \(\mathcal C\subset\mathfrak t\)。
给 \(v\in\mathfrak g\)，记 \(S_v=\sum_i [e_i,v]\otimes[e_i,v]\)，
\[
 \begin{split}
 B_v(t)&=\frac32\int_{\mathbb T^4}
           \log\det\!\left(I+\frac{2t S_v}{\lambda(p)}\right)
                                     \frac{dp}{(2\pi)^4},\\
 \mathcal F&=\{f\in H^1(\mathbb R^4,\mathfrak t):
           f(x)\in\mathcal C\ {\rm a.e.},\
           \operatorname{supp}f\ {\rm 紧},\ \|f\|_2=1\},\\
 G(f)&=\int|\nabla f|^2,\qquad
 I_f(a)=\sup_{t\ge0}\left\{t(G(f)-a)+\int_{\mathbb R^4} B_{f(x)}(t)\,dx\right\},
 \qquad I(a)=\inf_{f\in\mathcal F} I_f(a).
 \end{split}                                                        \tag{V1}
\]
\(S_v\) 作用在颜色空间，秩为轨道维数；允许 \(v\) 落在室壁。
在 \(SU(2)\) 基本度量下两个非零特征值均为 \(4|v|^2\)，
故 \(B_v(t)=3\int\log(1+8t|v|^2/\lambda)\)。

**结论五。** 任取 \(0<a<m\)，在 [RARE](RARE.md) 所述热力学极限上有
\[
              \boxed{\ \lim_{\beta\to\infty}
              -\beta^{-2}\log N_\beta(a/\beta)=I(a).\ }              \tag{V2}
\]
\(I\) 在 \((0,m)\) 连续严格递减，从无穷降到零。
对普通周期场的全周期算子，或普通周期场及其热力学极限上的 Dirichlet 矩形，
若 \(\log V/\beta^2\to w\in(0,\infty)\)，
且最短被测边与母周期除以 \(\sqrt\beta\) 趋于无穷，则每个固定 \(j\) 有
\[
                      \beta\lambda_j\to I^{-1}(w)
                            \quad\text{依概率}.                     \tag{V3}
\]
此处同一个母场供所有测试使用，所需独立性仅在条件于其余链接后出现。
这项刻画涉及低能事件的概率，不给本征向量的局域中心分布。

## 1　室代表与角向费用

写 \(\bar v\in\mathcal C\) 为伴随轨道的唯一室代表。
这里用与 [WEYL](../../2026-12-13/physical-orbit98/WEYL.md) 相同的紧群极大环面、
Weyl 群及闭室基本事实。所需距离恒等式为
\[
       \min_{g\in G}|v-R(g)u|=|\bar v-\bar u| .                     \tag{V4}
\]
把 \(v\) 放到室内，若它正则，最大化 \(\langle v,R(g)u\rangle\) 时一阶条件
\([v,R(g)u]=0\) 使另一点也在 \(\mathfrak t\)，故是 \(\bar u\) 的 Weyl 像。
对不在闭室的像沿违反的单根反射只会增大内积，有限轨道上到闭室为止。
非正则时从正则点逼近即可。于是取室代表为 1-Lipschitz。
另外若 \(v,z\in\mathfrak t\)，有 \(\langle z,[X,v]\rangle=0\)，
这是下界构造里不产生一阶交叉的原因。

令 \(p_x\) 为任意顶点向量，下方的角向剩余为
\[
 \mathcal A_B(U,p)=\sum_{e=(x,y)\subset B}
       \left(|R(U_e)p_y-p_x|^2-|\bar p_y-\bar p_x|^2\right)\ge0 .
\]
若有限盒上一列坐标满足 \(p_x\to v\) 对各点成立，
\(R(U_e)p_y-p_x=\epsilon y_e+o(\epsilon)\)，则
\[
       \liminf\epsilon^{-2}\mathcal A_B
           \ge\sum_{e\subset B}|\operatorname{pr}_{[\mathfrak g,v]} y_e|^2 .
                                                                    \tag{V5}
\]
对每条边用 (V4) 把第二平方上估为
\(|R(\exp(\epsilon X))R(U_e)p_y-p_x|^2\)。
除以 \(\epsilon^2\) 后对 \(X\) 取下确界，恰好去掉正交于轨道切面的残差。
在室壁处也成立，不需要轨道投影的连续性。

## 2　变分函数的性质

有 \(B_v(0)=0,\ B'_v(0)=m|v|^2\)，
\(B_v(t)\) 随 \(t\) 凹增，在 \(v\ne0\) 时严格凹且无界，
\(B'_v(t)\downarrow0\)。
由 \(\|S_v-S_z\|\le C(|v|+|z|)|v-z|\) 及矩阵对数行列式微分，
\[
  |B_v(t)-B_z(t)|\le C t(|v|+|z|)|v-z| .
\]
故每个有限 \(t\) 上积分关于 \(f\) 强 \(L^2\) 连续。
\(I_f(a)\) 有限要求 \(G(f)<a\)，此时唯一正极值点 \(t_f\) 满足
\[
                        \int B'_{f(x)}(t_f)dx=a-G(f).
\]
可只对光滑紧支的室值 \(f\) 取 (V1) 中的下确界。
确实卷积非负光滑核并归一，保持闭凸锥，且在 \(H^1\) 收敛。
在某个固定大 \(T\)，\(\int B_f(T)/T < (a-G(f))/2\)，
近似下仍严格小于相应的 \(a-G\)。用凹性，所有极大值都可限到 \([0,T]\)，
于是代价收敛。

为控制近极小列，\(0\le y-\log(1+y)\le C y^{3/2}\)，
四维 \(\lambda^{-3/2}\) 可积，所以
\[
      I_f(a)\ge \sup_{t>0}
       \{t(m-a+G(f))-C t^{3/2}\|f\|_3^3\}
        \ \ge\ \frac{c(m-a)^3}{G(f)^2}.                            \tag{V6}
\]
最后用 \(\|f\|_3^3\le \|f\|_2\|f\|_4^2\le C G(f)\) 的四维 Sobolev。
例如标量紧支 \(u\) 的 \(\|u\|_{4/3}\le C\sum_i\|\partial_i u\|_1\)
由各轴上的绝对积分上控 \(|u|\)、四式各取 \(1/3\) 次幂相乘，
再逐轴用三因子 Hölder 得到。应用于 \(u=|f|^3\) 即得所用式，随后由逼近推广。
这证明正性、\(a\downarrow0\) 的发散，
也说明紧含于 \((0,m)\) 的能区内有界代价的 \(G(f)\) 不能趋零。
任意光滑测试作足够大的空间伸缩给有限上端。

对 \(f_b(x)=b^{-2}f(x/b)\)，直接换元得
\[
       I_{f_b}(a')=b^4\sup_{s\ge0}
              \{\textstyle\int B_f(s)-s(a'-G(f)/b^2)\}.
\]
若 \(a'>a\)，取 \(b^2=a/a'\)，得 \(I(a')\le (a/a')^2 I(a)\)。
反之从较大能量移到较小能量，相差 \(\eta>0\) 时用
\(b^2=G(f)/(G(f)-\eta)\)，代价乘 \(b^4\)。
由 (V6) 对近极小列统一有 \(b\to1\)，这给双侧连续。

最后取固定非零归一光滑测试 \(f\)。在一块正测度区域，\(S_f\) 至少一根有正下界，
且 \(|f|\) 有界。对足够小 \(s>0\)，在
\(C\sqrt s\le |p|\le c_0\) 用 \(y-\log(1+y)\ge c y^2\) 于 \(0\le y\le1\)，得
\[
                 m s-\int B_f(s)\ge c s^2\log(1/s).
\]
因此 \(\sup_s\{\int B_f(s)-(m-2\delta)s\}=o(\delta^2)\)。
确实只须考虑趋零的 \(s\)，该处右侧损失超过任意固定倍数的 \(s^2\)。
令 \(b^2=G(f)/\delta\) 得 \(I(m-\delta)\to0\)。
上述论证没有假设变分极小点存在。

## 3　由局部事件传到两个极限

[上界](RATEUP.md) 证明任一固定 \(A\) 的边长 \(A\sqrt\beta\) 量级 Dirichlet 盒有
\[
 \limsup\beta^{-2}\log\Pr\{\beta\lambda_1^D\le a\}\le-I(a).          \tag{V7}
\]
[下界](RATEDOWN.md) 证明给任意 \(\eta>0\)，有固定 \(A\) 和边长
\((A+o(1))\sqrt\beta\) 的盒，在仅依赖接合外层、概率趋一的事件上
\[
  \Pr\{\beta\lambda_1^D\le a\mid U_{E_B^c}\}\ge e^{-\beta^2(I(a)+\eta)}
                       \quad(\beta\text{ 充分大}).                  \tag{V8}
\]
由 [RARE §1](RARE.md) 的平移截断，将
\({\bf1}_{[0,a/\beta]}(H)\) 与 \((a+\xi)/\beta\) 的局部第一根比较，
取 \(A\) 足够大后用 (V7)。
反向用能量 \((a-\xi)/\beta\) 的 (V8) 及有限体积内投影质量至少 \(\xi/a\)。
对数除以 \(\beta^2\)，再令 \(\eta,\xi\to0\)，由连续性得 (V2)。

同样，若 \(I(a)>w\)，选 \(\xi>0\) 保持 \(I(a+\xi)>w\)，
平移截断及 \(O(V)\) 个位置的并界排除低于 \(a/\beta\) 的第一根。
若 \(I(a)<w\)，选 \(\eta>0\) 保持 \(I(a)+\eta<w\)。
至少 \(c V/\beta^2\) 只互隔三格的盒可同时放入，(V8) 的外部条件
以趋一概率至少半数满足，因为不满足的期望比例趋零。
在共同外场下条件独立，成功数的条件均值指数发散而方差不超过均值，
故任意固定 \(j\) 个不相邻试验区均可找到，按极小极大得 (V3)。
这两端的局部概率不需独立 Wilson 母场。
