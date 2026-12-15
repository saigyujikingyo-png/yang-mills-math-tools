# 快高斯的时间衰减率可以取 \(c/n\)

沿用 [中心图](CENTER.md) 的 (C1)–(C5)。这里 \(n\) 为单位长度格步数，
\(T=nk,\ k=\lceil L\ell\rceil\)，\(\ell=\log H\)。
和 [TWIST_PLUS §2](../physical-matrixaudit105/TWIST_PLUS.md) 一样，
只移动空间缝，保留颜色缝。为在 \(k\asymp\ell\) 使用，
本页改用指数加权的预解式。重点是指数率中的 \(c\) 不带 \(y^{-C}\)。
所有 \(c,C\) 只依赖群、形状正紧集和固定符号预算。
\(\mathcal P=\ell^{O(1)}\) 可另依赖各个固定幂、\(L\) 和所取精度。

令 \(Z_b^{\rm fast}\) 表示 (C5)。对每个固定正整数 \(r\)，有
\[
 \left|Z_b^{\rm fast}/Z_0^{\rm fast}-1\right|
 \le\mathcal P\left(H^{-(r+1)/2}+
           \exp[-c k/(r+1)^2]\right)+\epsilon_\infty.              \tag{D1}
\]
结论对所有慢域及整空间平移一致，\(c\) 可与 \(r\) 无关。
特别地，选精度时先固定 \(r\)，再取 \(L\) 足够大即可。

## 1　零背景与高时间频率

本页暂固定 \(b,O\)。时间前移算子 \(U\) 带 (C3) 的端点识别，
\(P_i\) 是空间各轴前移，\(D_i=P_i-I,\ D_t=U-I\)。
\(v=(z,A)\) 逐片在 (C1) 规定的同一个 Euclidean 空间中。
以 \(d_0 v\) 表示面向量
\[
    (D_i z_l-D_l z_i)_{i<l},\qquad (D_i A-D_t z_i)_{i\le3}.
\]
令 \(\mathcal J_0\) 将一个颜色面向量映为直接项和全部加权行，
即 [HEALTH (H1)–(H2)](../physical-matrixwell105/HEALTH.md) 的零背景线性字，
故 \(\mathcal J_0^\dagger\mathcal J_0=M(P,U)\)。
\(M\) 采用截至 \(W\) 的实际符号。写 \(L_*=\mathcal J_0 d_0\)，这里星号指零背景。
定义 \(N(v)=\|L_*v\|_2\)。令 \(\nabla\) 含三根空间和一根时间差分。则
\[
 \begin{split}
 &\|\nabla z\|^2+\|D_s A\|^2=\|d_0v\|^2\le y^C N(v)^2,\\
 &\|v\|\le n y^C N(v),\qquad
 \|z\|+\|m(U)^{1/2} A\|\le C n N(v).                               \tag{D2}
 \end{split}
\]
最后一项的 \(m\) 为 \(M(0,t)\) 的电面标量，\(t\) 在这里是时间频率。
由 [SLOW §1](../physical-matrixwell105/SLOW.md)，
\(M(0,t)=\operatorname{diag}(b_0(t) I_3,m(t) I_3)\)。
空间反射和置换对截长同样成立。\(M(0,0)=I+O(\epsilon_\infty)\)，
\(M\ge y^{-C}I\)，各固定阶导上界为 \(y^C\)。

第一行是空间横向条件和差分外积恒等式，第二行首项由非零空间频率下端 \(c/n\)。
对 \(z\)，在四维频率模小于 \(y^{-C_1}\) 的区域，\(M\ge I/2\)，
可增大固定 \(C_1\) 或缩小阈值的常数。在补区直接由第一行得
\(\|z_{\rm high}\|\le y^{C'}N(v)=o(n)N(v)\)。因此 \(\|z\|\le CnN(v)\)。
对 \(A\) 要另作估计，因为没有 \(\|D_t A\|\) 这一项。
空间频率 \(|p|\le c y^{-C_2}\) 时，取 \(C_2\) 充分大，有
\(M(p,t)\succeq M(0,t)/2\) 对所有时间频率成立。
在每个共同频率上 \(D_s A\) 和 \(D_t z\) 正交，
故此区 \(\|m(U)^{1/2}D_s A\|\le \sqrt2 N(v)\)。
其余空间频率按第一行和 \(m\le y^C\) 付 \(y^{C'}N(v)=o(n)N(v)\)。
这证明 (D2)。这些分区均用 \(P_i,U\) 的共同酉谱分解，
不假设时间角距零有正下界。

对任意颜色面向量 \(F'\)，以及只有电面分量的 \(E'\)，还有
\[
 \|\mathcal J_0 F'\|\le C\|F'\|+y^C\|\nabla F'\|,\qquad
 \|\mathcal J_0 E'\|\le \|m(U)^{1/2} E'\|+y^C\|D_s E'\| .           \tag{D3}
\]
第一式把每个字的平移换成恒等，第二式只把空间平移换成恒等。
逐字望远镜并用一阶绝对字长矩即可。右边的首项来自取值矩阵本身，
并未把 \(y^C\) 乘在该项上。

## 2　固定整圈小量足以扰动

令 \(g_{i,j}=\operatorname{Ad}(\exp x_{i,j})-I\)。
在覆盖线上 \(g_{i,j+T}=O g_{i,j}O^{-1}\)，且
\[
     \sup\|g_{i,j}\|\le C\eta/n,\qquad
     \sup\|g_{i,j+1}-g_{i,j}\|\le\epsilon\mathcal P .
\]
令 \(d_x\) 由 \(d_0\) 把 \(D_i\) 换成 \(D_i+g_i P_i\)，保留 \(D_t\)。
\(\mathcal J_x\) 由 \(\mathcal J_0\) 逐字按原次序把空间前移换成
\((I+g_i)P_i\)，反向用逆，时间前移不变。
对真实快一阶算子有
\[
       L_b=\mathcal J_x d_x+E_x,\qquad
       \|E_x\|\le\epsilon\mathcal P,\qquad
       \|\mathcal J_x-\mathcal J_0\|\le y^C\eta/n .                  \tag{D4}
\]
确实，(C1) 用的是左指数增量。逐面微分时两条正边给增量及沿第一条边的搬运，
两条反边在去掉一个背景面因子后给相反的两项，见
[R91 HOLONOMY §4](../../2026-12-13/physical-renorm91/HOLONOMY.md)。
背景面误差由 (C2) 的 \(e,c\) 压在 \(\epsilon\mathcal P\) 内。
对搬运字微分产生的项也乘一个背景面颜色，负向及换基点按同一理由。
直接弦差的微分在恒等处是颜色等距嵌入，改动同阶。
最后一式用每步差 \(\le C\eta/n\) 和一阶字长矩。
这些估计不要求 \(g_i\) 对易。

由 (D2)，\(\|d_x v\|\le y^C N(v)\)。所以 (D4) 右边只须细估
\(\mathcal J_0(d_x-d_0)v\)。空间面只有 \(g_i P_i z_l\) 型项。
用 (D3) 第一式及乘积差分界，其范数至多
\[
    C\eta n^{-1}\|z\|+y^C(\eta n^{-1}\|\nabla z\|+\epsilon\mathcal P\|z\|)
                 \le (C\eta+o(1))N(v).
\]
电面有 \(g_i P_i A\)，用 (D3) 第二式。由椭圆性和固定阶导数上端，
\(m^{1/2}\) 的 Fourier 系数一次绝对矩至多 \(y^C\)，三次分部积分即得。
故逐个时间移位望远镜有
\[
 \|[m(U)^{1/2},g_i]\|\le\epsilon\mathcal P .
\]
这里 \(g_i\) 是时间乘子，跨缝在覆盖线上对 \(g_i\) 作上述共轭延拓，
空间恒定使 \(P_b\) 不添误差。于是电面项至多
\[
 C\eta n^{-1}\|m(U)^{1/2}A\|+\epsilon\mathcal P\|A\|
              +y^C\eta n^{-1}\|D_s A\|\le(C\eta+o(1))N(v).
\]
合并可得
\[
    \|(L_b-L_*)v\|\le(C\eta+o(1))N(v),\qquad
   c n^{-2} y^{-C}I\preceq A_b=L_b^\dagger L_b\preceq C y^C I .    \tag{D5}
\]
这给 (C5) 要用的快球尾界。仅用 \(M\ge y^{-C}I\) 做全部相对比较，
不够证明对固定 \(\eta\) 的 (D5)。

## 3　时间指数权

设 \(h_j\) 是 \(T\) 周期实序列，
\[
    \|\Delta_t h\|_\infty\le\kappa/n,\qquad
    \|\Delta_t^2 h\|_\infty\le 2\pi\kappa/n^2,\qquad 0<\kappa\le1 ,
\]
这里 \(\Delta_t\) 为标量前差分。对边、面、行均在**起始时间层**
乘 \(e^{h_j}\)。这保持每片的线性约束。上标 \(h\) 表示 \(e^h(\cdot)e^{-h}\)。
每个字的权比最多 \(e^{C\kappa(W+1)/n}=O(1)\)，
故 (D4) 的 \(E_x^h\) 仍至多 \(\epsilon\mathcal P\)，且
\[
 \|\mathcal J_x^h-\mathcal J_x\|\le C y^C\kappa/n,\qquad
 (d_x^h-d_x)v=(0,-\alpha_j U z),\quad
 \alpha_j=e^{h_j-h_{j+1}}-1 .
\]
\(|\alpha_j|\le C\kappa/n,\ |\alpha_{j+1}-\alpha_j|\le C\kappa/n^2\)。
因此 \(d_x^h v\) 的范数至多 \(y^C N(v)\)。用 (D3) 第一式，
\[
 \|\mathcal J_0(0,\alpha_j U z)\|
    \le C\kappa n^{-1}\|z\|+
            C y^C\kappa(n^{-2}\|z\|+n^{-1}\|\nabla z\|)
    \le(C\kappa+o(1))N(v).
\]
合并 (D4)–(D5)，对两个符号都得
\[
           \|(L_b^{\pm h}-L_b)v\|\le(C\kappa+o(1))\|L_b v\| .
\]
先固定 \(\eta\)，再取 \(\kappa>0\) 足够小。由
\(A_b^h=(L_b^{-h})^\dagger L_b^h\)，对所有 \(s\ge0\) 有
\[
 \left\|(A_b+s)^{-1/2}(A_b^h-A_b)(A_b+s)^{-1/2}\right\|\le1/2.
\]
两侧各乘 \((A_b+s)^{-1/2}\) 展开逆得
\[
         \| e^h (A_b+s)^{-1}e^{-h}\|\le 2/(s+\mu),\qquad
         \mu=c n^{-2}y^{-C}.                                      \tag{D6}
\]
整个论证没有使用 \(e^{\sup h-\inf h}\) 作为损失。

给定一个起点层 \(j_0\)，取
\[
       h_j=\frac{\kappa T}{2\pi n}\cos(2\pi(j-j_0)/T).
\]
若两层的循环距离至少 \(\lambda T,\ 0<\lambda\le1/2\)，
则 \(h_{j_0}-h_j\ge c\kappa\lambda^2 k\)。
因此 (D6) 给此两层的预解式块上端
\(2 e^{-c\kappa\lambda^2 k}/(s+\mu)\)，对层集合可直接相加，多损失 \(\mathcal P\)。

## 4　移动空间缝并比较条件积分

给定至多 \(r\) 个时间窗口，各半宽 \(w=o(n)\)，令 \(I\) 是它们的并。
在距所有窗口至少 \(T/(8(r+1))\) 处选一条整数新缝 \(a\in\{1,\ldots,T-1\}\)，
利用中心间的最大空弧即可。以下固定 \(r\) 后取充分大 \(H\)。
对 \(j<a\) 保持原快变量，对 \(j\ge a\) 同作 \(P_{-b}\)，记为 \(D_a\)。
原缝处 \(P_{-b} O P_b=O\)；在时间覆盖线上跨原缝的短窗口也因此整体对齐。
由 [TWIST_PLUS §2](../physical-matrixaudit105/TWIST_PLUS.md) 的逐行换元，
\[
 \widehat A=D_a A_b D_a^*,\qquad
 \widehat A-A_0=1_J(\widehat A-A_0)1_J
\]
其中 \(J\) 是新缝的 \(C w\) 邻域，\(A_0\) 指同一慢域上 \(b=0\) 的算子。
输出行仅在每个起始层聚合后比较。窗口内的每个 \(G_{b,j}\) 变成 \(G_{0,j}\)。
\(D_a\) 在每片正交，故 (D6) 的块估计同样适于 \(\widehat A\)。
这里 \(I,J\) 仍相距至少 \(T/(16(r+1))\)。用预解式恒等式，
\[
 \left\|1_I\big[(\widehat A+s)^{-1}-(A_0+s)^{-1}\big]1_I\right\|
       \le\mathcal P\, e^{-c k/(r+1)^2}(s+\mu)^{-2}.               \tag{D7}
\]
上式两个输出索引均在 \(I\)，包括不同窗口之间的块。

取 \(s=0\) 即得联合边缘的协方差差上界。压缩在整片独立坐标上，
由 (D5) 协方差最小根至少 \(c y^{-C}\)。
按 [AUDIT §1](AUDIT.md) 的高斯相对熵计算，两份边缘全变差至多
\(\mathcal P e^{-c k/(r+1)^2}\)。
对每一时间对角块可另选一条新缝，把 (D7) 对 \(s\in[0,\infty)\) 积分，
用 \(\int_0^\infty(s+\mu)^{-2}ds=\mu^{-1}\)。
对角块在本片的迹不受 \(D_a\) 影响，且
\(\log x-\log y=\int_0^\infty[(y+s)^{-1}-(x+s)^{-1}]ds\)。
因此
\[
                |\log\det A_b-\log\det A_0|\le\mathcal P e^{-c k}.
\]
这里在取迹前用谱演算逐对角块写对数的积分表示。

最后将 (C5) 中的外层指数展到 \(r\) 阶，余项由 (C4) 至多
\(\mathcal P H^{-(r+1)/2}\)。每个乘积先按窗口移动缝，再以联合高斯的全变差上界支付。
全体上确界按 \(\sum_j\|G_{b,j}\|_\infty\) 计，毋须对可测插入求导。
(C5) 中两个期望均趋于一，除法只花有界因子。这就证明 (D1)。
