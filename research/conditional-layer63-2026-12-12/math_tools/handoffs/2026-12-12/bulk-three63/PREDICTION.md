# 实际多层站点预测的二次展开

采用 [CALENDAR (333)–(334)](../bulk-two62/CALENDAR.md)、[SIGNAL (358)–(361)](../bulk-two62/SIGNAL.md) 的 Run 和记号。此页开始用 \(K=J_r\) 表最后卷积次数。[COVARIANCE](COVARIANCE.md) 的 Green 核改写为 \(K^{\rm D}\)。\(P\) 为真实末步加噪前的预测表，\(W=n^{(r)}P\)，\(T_i=\prod_{j\le i} L_j,\ T=T_r,\ p_i=T/T_i\)。取
\[
    S=\lfloor\beta^{1/3}\ell^{-3}\rfloor,\quad
         1\le r,\quad T\le\beta^{1/3}\ell^{-5},\quad
      \sigma=\frac1{\sqrt\beta\,K},\qquad \rho=\frac{\ell}{\sqrt\beta}.
                                                                    \tag{406}
\]
\(K\to\infty,\ K\le C\ell^{1/3},\ L_r\ge2^{K^2}\)。原格一盒的墙及合格条件依 (391)，\(a\le C\ell^3/\sqrt\beta\)。只看反向读取完全落在该盒内的一个或多个输出键，包括每步所有站点补丁、标签、替代路径。每根键全部读取的原格半径至多 \(C K T\)，见 [TRAIN (336)](../bulk-two62/TRAIN.md)。取该反向范围内 \(i<r\) 的加噪对数 \(z_i\) 在球 \(|z_i|\le\rho\) 中，最后一步置 \(z_r=0\)。

## 1　平滑分支的绝对系数和

在每步按 [SIGNAL §1](../bulk-two62/SIGNAL.md) 取 \(g_s=p_s^{-1}\)，其中 \(p_s\) 是站点框架 \(h_s(x)\) 的加权平均到群的最近点，取 \(h_s(0)=I\)。每层在选择该规后再于新规抽噪声。总称末步代表为 \(P'\)，记 \(\mathfrak p=\log P'\)。对未取规前的真实场，完全相同的代表可将已抽噪声逐次按起点共轭而得，见第 2 节。令
\[
     x=(A,z_1,\ldots,z_{r-1}),\qquad
     \mathcal L_0=A,\qquad
   \mathcal L_i=\mathcal A_i\mathcal L_{i-1}+z_i .
\]
\(\mathcal A_i\) 是 [DIRECTION (313)](../bulk-two62/DIRECTION.md) 的平坦路段平均。存在确定的对称双线性算子 \(\mathcal Q_r\)，使
\[
 \begin{split}
   \mathfrak p(x)&=\mathcal L_r(x)+\mathcal Q_r(x,x)+\mathcal R_r(x),\\
   \|\mathcal Q_r\|_{\rm abs}&\le C K^2 T^2,\qquad
       \|\mathcal R_r(x)\|_\infty\le C K^4 T^3 a^3 .
 \end{split}                                                       \tag{407}
\]
这里对每个输出行，将每一对输入边位置和层号固定，取颜色双线性算子范数，再对这些位置对求和，最后取行上确界，记作 \(\|\cdot\|_{\rm abs}\)。它控制代入数组的上确界，亦控制逐对协方差的收缩费用。每一对位置的双线性算子在共同伴随变换下等变。系数不读墙和标签。

证明先作一步。令输入边对数为 \(B\)，\(H=(J_i+3)L_i\)，\(d_*=H\|B\|_\infty+\|z_i\|_\infty\ll1\)。在 [FRAME (218)](../bulk-loop61/FRAME.md) 保障的分支上，\(q_x=\log h_s(x)\) 有 \(\|q\|_\infty\le C H\|B\|_\infty\)。由 [REPLICA §1](../bulk-loop61/REPLICA.md) 的站点方程
\[
 0=\operatorname{avg}_{y,\pi}
       \Pi\big(e^{q_x} U_{s;x,y,\pi}(B)e^{-q_y}-I\big) .
\]
中心方程也成立，因无锚定问题左乘共同群元不改变极值，锚点并未去掉此方程。展开右边至二阶。每条路至多 \(CH\) 个指数因子，反向边取负。沿所有对数乘以 \(t\in[0,1]\) 的曲线，三次导数按逐项插入总计至多 \(C d_*^3\)，因为未微分因子酉且路长有限。二次项的 \(B,B\)、\(B,q\)、\(q,q\) 系数绝对和分别至多 \(CH^2,CH,C\)，平均保持这些界。线性部分为 \(q_x-\operatorname{avg}_y q_y\) 加一行绝对和至多 \(CH\) 的 \(B\) 线性项。减去中心方程，利用 \(q_0=0\)，立得
\(q_x=\Lambda_x B+O(d_*^2)\)，\(\|\Lambda_x\|_{\rm abs}\le CH\)。
代回二次项，变化至多 \(C d_*^3\)，故 \(q\) 具有上述二次展开，其 \(B,B\) 系数绝对和至多 \(CH^2\)。

再对
\(p_s=\pi_G(\sum_x\omega_i(x)e^{q_x})\) 和
\(Q_b=\pi_G(\sum_x\omega_i(x) Z_{b,x})\)
作同样展开。\(Z_{b,x}\) 是站点两端框架夹住的有向直积。最近点投影 \(\pi_G\) 在单位元的固定邻域有一致的前三阶导数界。于是
\(\log(e^{z_{i,b}}p_s^{-1}Q_b p_t)\) 的一步展开为
\[
     \mathcal A_i B+z_i+
           \mathcal B_i((B,z_i),(B,z_i))+O(d_*^3).
\]
线性项由 [TRAIN (337)](../bulk-two62/TRAIN.md) 的站点消去，改用真对数也有同一微分。\(\mathcal B_i\) 的三组绝对和上端依次为 \(CH^2,CH,C\)。所有运算在共同共轭下等变，故 Taylor 系数逐项等变，极化可取对称双线性。

由 (336) 的同一求和，对任意固定 \(m\ge0\)、\(b\ge1\) 有
\[
         \sum_{j\le i}(J_j+3)^m T_j^b
                   \le C_{m,b} J_i^m T_i^b .                      \tag{408}
\]
实际各步小对数可按 (337)–(338) 的第二式归纳得 \(\|B_i\|_\infty\le 2T_i a\)。对数和弦距互换时，二阶差已包含在该一步误差内。这里 \(K^2 T a=o(1)\)。\(\mathcal L_i\) 的绝对行和至多 \(T_i(1+\sum_{j\le i}1/T_j)\le2T_i\)，因为平坦算子每行非负权之和恰为 \(L_i\)。定义 \(\mathcal Q_0=0\)，每步将 \(\mathcal Q_{i-1}\) 乘 \(\mathcal A_i\)，再加入以 \((\mathcal L_{i-1},z_i)\) 为两个参数的 \(\mathcal B_i\)。由 (408)
\[
        \|\mathcal Q_i\|_{\rm abs}
         \le C\sum_{j\le i}(T_i/T_j)(J_j+3)^2 T_j^2
                       \le C J_i^2 T_i^2 .
\]
直接用实际上确界在一步展式中估计二次及以上项，得
\(\|B_i-\mathcal L_i\|_\infty\le C J_i^2 T_i^2 a^2\)。
在第 \(j\) 步二次项中将实际 \(B_{j-1}\) 换成 \(\mathcal L_{j-1}\)，因 \(J_{j-1}\le J_j+1\) 且 \(j=1\) 时无误差，费用连同该步三阶尾至多 \(C(J_j+3)^4 T_j^3 a^3\)。以后各级只按线性权 \(T/T_j\) 传递上述差。用 (408) 求和即得 (407)。这一确定展开本身也适用于 (358) 的 \(T\le\sqrt\beta\,\ell^{-6}\)。

## 2　条件预测均值及其余波动

固定任意合格外墙。原场在整个切片 (391) 内，中间噪声作上述逐边球限制。此条件下输入 \(x\) 有精确乘积律
\[
                 \mu(dA)\prod_{i<r,b}\nu_i^\rho(dz_{i,b}).
\]
这里仅取反向读取范围中的球因子，\(\nu_i^\rho\) 为原惩罚噪声的小对数球内归一律。证明从真实逐次标签和噪声出发，每层在抽到标签后才施加上述顶点规范。噪声按起点作共轭，仍有相同条件乘积律，球事件也不变。取规只读此前输入及本层预测，不读本层新噪声。局部小规内预测不读标签。由条件概率的迭代及规范等变，所得局部函数及球事件恰有上述表示。只对单个原盒作此次条件化，允许其他原盒重叠。

写 \(u=E_\mu A\)，并令
\[
       m(v)=\mathcal L_r(v,0)+
               \mathcal Q_r((v,0),(v,0)),\qquad
       f=\mathcal A_{r:1}(A-u).
\]
对每根输出键，在以上乘积律下
\[
 \begin{split}
    |E\mathfrak p_e-m_e(u)|
              &\le C(K^2 T^2 a\ell/\beta+K^4 T^3 a^3),\\
  \|(\mathfrak p_e-E\mathfrak p_e)-f_e\|_{L^2}
              &\le \frac{C}{\sqrt\beta}
                     \left(\frac{\delta_N S}{T}+\frac1{K L_r}\right),
   \qquad \delta_N=C K^2 T a .
 \end{split}                                                       \tag{409}
\]
对第一式，每个 \(z_i\) 反演对称而中心化。中间噪声同边协方差的颜色张量伴随不变，按 (407) 逐对收缩得到 Lie 代数不动向量，必为零。异边或不同输入层协方差为零。按 [COVARIANCE (396)](COVARIANCE.md) 将原场的每对协方差换成 \(K^{\rm D}_{ef}I/\beta\)，同理消去，剩余的逐对误差至多 \(C a\ell/\beta\)。用 (407) 的绝对和及余项即证。

对第二式，(361) 在本地全片成立。把其左速度再变为真对数的微分只多出 \(O(Ta)\) 相对误差，因为 \(P'\) 在距一 \(C T a\) 内，\(Ta\le C\delta_N\)。换回未缩放的 \(A,z_i\)，对 \(G_e=\mathfrak p_e-f_e\) 得
\[
     \|D_A G_e\|_{2\to2}\le C\delta_N/T,\qquad
                   \|D_{z_i}G_e\|_{2\to2}\le C/(Kp_i).
\]
对 \(A\) 用 (392) 及 \(\|X\|_2\le CS\|dX\|_2\)。各球噪声用 [NOISE §1](../bulk-two62/NOISE.md) 的强凸性及 \(C/\beta\) Poincaré 常数。张量化后用 \(\sum_{i<r}p_i^{-2}\le C/L_r^2\)，得到第二式。空和为零。

要求整行反向读取位于 [MEAN (405)](MEAN.md) 的 \(B_{c_1 S}\) 内。可用那里 \(O(\ell^5)\) 自然对数单位的格号重造 \(u_{\rm app}\)。在半径 \(2a\) 的数组中 \(m\) 按上确界的 Lipschitz 常数至多 \(T+C K^2 T^2a\le2T\)。故
\[
             \boxed{\qquad
        \|\mathfrak p_e-m_e(u_{\rm app})-f_e\|_{L^2}=o(\sigma).
                  \qquad}                                         \tag{410}
\]
确实，把各项上端除以 \(\sigma\)，得
\[
 C\left(
 K^3 T^2 a\ell/\sqrt\beta +K^5 T^3 a^3\sqrt\beta
          +K^3 S a+L_r^{-1}
          +K T\sqrt\beta(S^2a^3\ell+\beta^{-3})\right)=o(1).
\]
其中第二项至多 \(C K^5\ell^{-6}\)，最后括号中的主项至多 \(C K\ell^{-1}\)。误差对合格墙及所有允许层数统一。这里 \(f\) 只作为原切片上中心化的随机数组使用，无须其分布接近独立高斯。
