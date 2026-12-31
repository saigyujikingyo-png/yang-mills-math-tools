# 两个旁观周期可任意慢增的原路时钟

2026-12-30。本节不使用伴随长圈的集中。以 [#306 的原场、三条路与式 (2)](../physical-liftclock306/README.md) 为准。纵向 \(x\) 周长 \(N\)，固定步的借道方向 \(y\) 周长 \(Y\)，后两轴周期 \(Z,W\)，记
\[
 M(t)=\min(t,Z)\min(t,W),\qquad n=\min(Z,W),\qquad
 \varepsilon=\beta^{-1/2}.
\]
令所有周期与 \(\beta\) 趋于无穷，奇偶任意。若
\[
              \boxed{\varepsilon Y^3 M(Y)\longrightarrow\infty,}       \tag{B1}
\]
则对任意预定双表、任意不重复的 \(k\le N\)，[SP1](../physical-sequence305/Sparse.md) 的原场角色、相对与联合热密度及 [C1](../physical-sequence305/Capacity.md) 的预定码本结论均成立。例如 \(Y\gtrsim\beta^{1/6}\) 时两个旁观周期可以任意慢增。若两者都大于 \(Y\)，B1 正好要求 \(Y\gg\beta^{1/10}\)。这是充分条件。另一路 [对数条件](LogProof.md) 允许绕过短借道圈，两个结论各自独立。

## 1　半径与两次分部的目标

以下 E 指 [Second E3–25](../physical-liftclock306/Second.md)。只需处理 \(N/\beta\to\infty\)，短纵圈另在末段交代。取 \(r_0>0\) 解 \(\varepsilon r_0^3 M(r_0)=1\)，\(m_0=M(r_0)\)，
\[
         g=\min\big\{(Y/r_0)^{1/2},m_0^{1/12}\big\},\qquad
         R=\lfloor g r_0\rfloor ,\qquad T(t)=1/(t\sqrt{M(t)}).
\]
\(r_0\to\infty,\ m_0\to\infty,\ Y/r_0\to\infty\)，最后一点由 \(M(vt)\le v^2 M(t)\ (v\ge1)\) 和 B1。故 \(g\to\infty,\ R=o(Y)\)，且
\[
 \frac{T(R)^2}{R\varepsilon}\lesssim g^{-3},\qquad
 \frac{\varepsilon R^2}{T(R)}\le g^4/\sqrt{m_0}=o(1).            \tag{B2}
\]
特别 \(\varepsilon R^3=o(1)\)，\(R\ll N\)。第二式对所有更小半径一致成立。

对 \(1\ll b\le R\) 以 \(b\) 代 E 中的半径，写 \(T=T(b)\)。\(H=\operatorname{Ad}W_{[-4b,0)}\) 是真实中点前缀，\(\mathcal E_b\) 读时间距离超过 \(3b\) 的原边。证明
\[
       \big\|E[H\beta v_0\mid\mathcal E_b]\big\|_p
                       \le C_p T^2/b+o(\varepsilon) .              \tag{B3}
\]
小量沿任意 \(b\to\infty,\ b\le R\) 的序列成立，\(p<\infty\) 固定。小半径处另用单步有界矩。半径随滞后改变是必要的证明步骤。只固定最短横周的一小部分并将其截断误差乘 \(R\)，不能覆盖任意慢增的 \(n\)。

在覆盖上取先 \(x\)、再 \(y\)、再两个旁观方向的坐标树。E5–6 保持，截断对两个旁观坐标同时反向取偶。\(u_j=d^*v^{(j)}\) 只有 \(x,y\) 分量，\(j=0,1\)。所有平移像仅在
\(\mathcal L=\{(0,0,l Z,m W):l,m\in\mathbb Z\}\)，支撑所及的每根原边至多 \(C b^2/M(b)\) 份。E7 中每张片的高斯方差上端改为
\(C b^{-5} b^2/M(b)\)。各片合计至多 \(CT^2\)，同一原边共用一份噪声。树路可重复，仍按 E7 将路径差用长度乘单边差平方和上控。两次替换误差分别 \(O_p(\varepsilon b)\)、\(O_p(\varepsilon b^2)\)，由 B2 吸收。于是
\[
           \|b_j\|_p\le C_p b^{-j}T,\qquad b_j=\xi(d^*\psi_j).   \tag{B4}
\]
E8–11 的作用导数按提升面重排原样成立，特别 \(\|Q_j\|_p\lesssim b^{2-j}\)，余项 \(O_p(\varepsilon^2 b^{4-j})\)。以下分别补散度、树路导数与一次非中心项。

## 2　用逆读的两个后缀消去散度

固定正边 \(e\)，式 E8 的一项由其提升 \(g=(z,z')\) 给出。\(T_z\) 如读到 \(e\)，必沿 \(x\) 或 \(y\) **逆读一次**。因为这两轴没有绕圈，树路在该轴到达 \(z\) 的坐标，能经过起于该坐标的正边只可能由下一格逆行而来。后两坐标须为周期倍数，且 \(x\) 边还要求 \(y=0\)。故
\(T_z=S U_e^{-1}D\)，其中 \(D\) 是两段整圈的乘积，\(S,D\) 不读 \(e\)。在左乘速度基 \(e_i U_e\) 中，单位权散度为
\[
    \sum_{i=1}^3\langle e_i,\operatorname{Ad}_{D^{-1}}
                 [e_i,\operatorname{Ad}_{U_e S^{-1}}e_\alpha]\rangle .     \tag{B5}
\]
这是正交阵乘固定反对称阵的迹。零后缀的项严格为零。将 \(w=(0,0,lZ,mW)\ne0\) 与 \(-w\) 配对，权相同，因为 \(u_j\) 的差分只在前两轴。若 \(D=AB\)，反向后缀为 \(A^{-1}B^{-1}\)。按 [Mirror M2](Mirror.md) 的逐面交换，与 \(D^{-1}\) 的差为 \(O_p(\varepsilon |w|^2)\)，包括原面反复出现的情形。正交矩阵与其转置之和对称，所以 B5 的配对和也有此上端。沿 \(x,y\) 求绝对权之和至多 \(C|w|^{-1-j}\)，给
\[
       \|D_j^\alpha\|_p
       \le C_p\varepsilon\sum_{0<|w|\le Cb}|w|^{1-j}
       \le C'_p\varepsilon b^{3-j}.                               \tag{B6}
\]
E9 中只在原边上分部一次，散度的固定阶矩已经足够。独立地，在 E23 的固定面收缩上，M2 及 E13 将 \(d A_1\) 的反对称部分控为 \(O_p(\varepsilon n^{-3})\)。零移项为标量，非零移项的换框误差为 \(\varepsilon\sum_{w\ne0}|w|^{-3}\lesssim\varepsilon n^{-3}\)，不需要 E17 的对称部分。

## 3　相邻树路先相减

用 E14–16 的 \(A_{j,g},\Gamma_{j,z},\Lambda_{j,g}\)。记 \(r=1+|z|_\infty\)。单边及沿 \(x\) 或 \(y\) 的直线绝对权满足
\[
 \sup_g\sum_w|u_j(g+w)|\le C,\qquad
 \sum_{g\in I}\sum_w|u_j(g+w)|\le C
        \begin{cases}\log(2b)&j=0,\\1&j=1.\end{cases}                \tag{B7}
\]
右侧比较三维球壳中的 \(r^{-3-j}\)，直线与两旁观轴互异，允许固定偏移。树上后两段无插色。E15 给
\[
 \varepsilon Z_j^\alpha\xi_g=\Lambda_{j,g} e_\alpha+
                 O_p(\varepsilon r\log(2b)),\qquad d\Lambda_j=d A_j .
\]
在固定邻域内可写成精确的 \(\Lambda e_\alpha\) 加 \(\varepsilon\) 乘确定有界系数的一次式加 \(o_{L^p}(\varepsilon)\)。因为该一次式的系数中，固定长度树路的所有非零镜像总权都是 \(O(n^{-3-j})\)，而零像的 \(P_{z,0}=I\)。这里**没有**把 \(\Lambda e_\alpha\) 的小矩阵误差说成 \(o(\varepsilon)\)。

对 \(j=0\) 有较强的点估计
\[
      \|\Lambda_{0,g}\|_{L^p}\le C_p\big((1+|x|)^{-1}+\varepsilon b\big).
                                                                       \tag{B8}
\]
若 \(g\) 为旁观轴边，\(\Lambda=0\)。若为 \(y\) 边，树路只差一项，直接对两个旁观坐标求和。若为 \(x\) 边，\(\Gamma_z-\Gamma_{z'}\) 先给轴上一项，再给
\[
       \sum_{j=0}^{y-1} \big(A_{0,y}(x,j,0,0)-A_{0,y}(x+1,j,0,0)\big)
\]
（负向作有向和）。单边 \(A_{0,g}\) 和轴上一项均有 \(C/(1+|x|)\) 上端。取 \(x\) 差时，落在 \(u_0\) 上有 \(Cr^{-4}\)，由 E6 同一格林一阶差估计再取一次差分。沿 \(j\) 及两旁观轴求和后至多 \(C/(1+|x|)\)。落在 \(P\) 上用 E13 付 \(C_p\varepsilon r\)（此处 \(r\) 按平移后的坐标算）。于是误差至多 \(C_p\varepsilon\sum_{|z'|\le Cb,z'\in\mathbb Z^3}(1+|z'|)^{-2}\le C'_p\varepsilon b\)。这一步使前缀总长的对数不进入一次非中心项。

对原前缀的导数，B7 给 \(|Z_0^\alpha H|\le C\log(2b)\)。对 \(j=1\) 还有
\[
           Z_1^\alpha H=H L_\alpha^{\rm pre}
                  +O_p(n^{-3}+\varepsilon b),\qquad |L_\alpha^{\rm pre}|\le C .     \tag{B9}
\]
在 E18 的固定树框架中，对前缀上固定横偏移的时间直线，先对时间求和再对两旁观轴求和。非零像绝对权至多 \(C\sum_{w\ne0}|w|^{-3}\le C'n^{-3}\)。零像按 E18 取确定导数。对中点小分母作 E18 同一光滑延拓，单面任意阶矩及 \(b=O(\beta^{1/6})\) 保证代回的误差比任意预定负幂都小。

## 4　消去非中心项，无最短轴的对数损失

对固定邻域的任一边，\(E[H_{\ell m}\xi_g^\alpha\mid\mathcal E_b]\to0\) 在每个固定 \(L^p\) 成立。同一论断适用于 \(X_0,X_1\) 的齐次三次式。将 [P12–13](../physical-sequence305/Projection.md) 用于半径
\[
          b'=\left\lfloor\min(b/2,n/128,\beta^{1/8})\right\rfloor\to\infty
\]
即可。把前 \(4b-4b'\) 步从较小半径的外部条件中提出，再用塔性质。也可以先对固定短树用单面的 P12，再对三次式做一次分部。无需在全部大壳同时取得小的一次矩。

在 E21 中对 \(X_0\) 分部。除 \(\varepsilon Z_0 Q_1\) 外，B4、E10、B6–7 的费用合计
\[
     O_p\big(bT+\varepsilon b^3+\varepsilon^2 b^5+
        \varepsilon b\log(2b)+\varepsilon^2 b^4\big)=o_{L^p}(1).
\]
其中 \(bT=M(b)^{-1/2}\to0\)。以下所有导数项均乘原 \(H_{\ell m}\) 后条件平均。先固定有限个壳，在其上 \(A,\Gamma\) 可换成确定零像加 \(o_{L^p}(1)\)，余下的线性项用前述固定邻域投影。这一步只要求 \(o(1)\)。为放开壳，分别估计 E11 的三种导数。

* 落在 \(q_p\) 或 \(L_{p,g}\) 上。在 \(r\asymp t\) 的二幂壳中，B8 前的绝对系数连同余下因子，按 E5 的固定阶矩，分别至多 \(C_p |du_1|t,C_p|u_1|\)，均为 \(O_p(t^{-4})\)。每个时间坐标有 \(O(t^3)\) 项。由 B8 及 B7 的非线性误差，一壳至多
\[
          C_p\big(t^{-1}\log(2t)+\varepsilon b+\varepsilon t\log(2b)\big).
\]
二幂壳尾的首项可求和，另两项全和趋零。
* 落在 \(d\xi\) 上。按 E13 和 B7 逐边换框，再取旋度，得到
\[
 \varepsilon Z_0^\alpha(d\xi)_p
    =\sum_w du_0(p+w)P_{z_p,w}e_\alpha+O_p(\varepsilon b\log(2b)).
\]
误差乘 \(\sum|u_1|r\le Cb\) 仍趋零。主项一壳的绝对上界为
\[
 C_p t^{-3}\sum_{|z|\le Ct}\sum_{w\in\mathcal L}(1+|z+w|)^{-4}
       \le C'_p t^{-1}\log(2t).
\]
确实 \(|w|\le 2Ct\) 有 \(O(t^2)\) 份，每份四维和 \(O(\log(2t))\)。更远的 \(w\) 以 \(Ct^4|w|^{-4}\) 求和，至多 \(C't^2\)。这仍是可求和的二幂尾。

故 E21 成立。对 \(X_1\) 作 E23 第一次分部，B6 中 \(\varepsilon D_1\) 为 \(o_{L^p}(\varepsilon)\)，E10 余项同样成立。前缀导数用 B9，固定收缩用 B6 后的 M2 及 B7 后的线性式，因而
\[
 E[H(X_0\times X_1)\mid\mathcal E_b]
      =E[H(X_0\times b_1)\mid\mathcal E_b]+o_{L^p}(\varepsilon).       \tag{B10}
\]

第二次对 \(X_0\) 分部。除 \(b_0\)、\(Z_0 b_1\) 外各项除以 \(\varepsilon\) 后合计至多
\(C_p(T/b)(b^2+\varepsilon b^4+\log(2b)+\varepsilon b^3)=o(1)\)。
在 \(\varepsilon Z_0 b_1\) 中，B7 的余项至多 \(C_p\varepsilon\log(2b)/b\)，因为 \(\|d^*\psi_1\|_1=O(b^{-2})\)。树的端点项由闭流精确消去。其余保留全部移格的绝对值，按 E24 得
\[
  C_p b^{-6}\frac{b^2}{M(b)}\sum_g |u_0(g)|
                  \le C'_p/(b^3 M(b))=C'_p T^2/b.                    \tag{B11}
\]
这项在 \(b<R\) 可以远大于 \(\varepsilon\)。边界乘积用 B4 也为 \(O_p(T^2/b)\)。按 E24 后的四元数公式，线性修正是 \(\varepsilon\) 乘固定三次式，故 B3 成立。

## 5　逐滞后衔接

在 [Support 第三节](../physical-liftclock306/Support.md) 的每个短段前加 \(10R\) 的临时前缀。半径 \(R\) 的末投影由 B2–3 为 \(o_{L^p}(\varepsilon)\)。滞后 \(j\le4R\) 的前侧投影，用 \(b=\lfloor j/4\rfloor\) 并提出更早的共同旋转，按塔性质得
\[
 \|E[F_a\mid\mathcal P_{a-j}]\|_p
     \le C_p\big((1+j)^{-3}/M(1+j)+\varepsilon\big).                  \tag{B12}
\]
取整与小半径只改变常数。沿任意发散半径成立的 B3 给统一上端，否则沿违例子列半径必发散。B12 取代 E25，去掉 \(n^{-5}\) 项。每个方向固定滞后至多有 \(t\) 个有支撑的配对，\(R\varepsilon=o(1)\)，二幂档分列费用至多
\[
   C_p\sqrt t\sum_{j=1,2,4,\ldots\le 8R}
                   \sqrt j\big((1+j)^{-3}+\varepsilon\big)=O_p(\sqrt t).
\]
固定滞后用 [Joint](../physical-tube288/Joint.md) 的有限维极限，先固定再放开，故 [SP2](../physical-sequence305/Sparse.md) 的二阶与全部固定阶上端保持。余下切口、共同段、L7 及原场尾界逐项沿用 Support 第 3–4 节。\(N/\beta\) 有界的子列用同节固定段三角，覆盖所有纵长。证明没有对随原场改变的号序取上确界。
