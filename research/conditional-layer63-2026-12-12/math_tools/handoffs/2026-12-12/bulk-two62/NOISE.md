# 同一两步抽样能恢复非线性目标的模

沿用 [SETUP](SETUP.md) 与 [DIRECTION](DIRECTION.md) 的读数。令
\[
      \eta=K^{-1/32},\qquad \widehat z_i(W)=|{\cal Z}_i(W)|.
\]
对 [SETUP (311)](SETUP.md) 中任一盒有裕度的原输入以及其全部 \(q\) 个测试中心，有
\[
 \boxed{\quad
   \Pr\!\left\{\max_{1\le i\le q}
               \big|\widehat z_i(W)-|Z_i(A)|\big|>\eta
                           \ \middle|\ U\right\}
       \le C e^{-c\ell^2}+C q e^{-c K^{1/16}}=o(1).
 \quad}                                                            \tag{318}
\]
左边为真实联合历史的条件输出，\(Z_i\) 保留中间噪声的小球条件均值。该式不要求上端对不同盒同时成立于同一噪声事件。

## 1　两次噪声的小球条件律

先将所求盒实际读取的两步噪声限制到 (312) 前所述的小球，条件误差已由 [SETUP §3](SETUP.md) 给出。任一层的噪声 Lie 对数 \(z\) 在 \(|z|\le r_\beta\) 的条件密度相对平直坐标正比于
\(e^{-\kappa s_G(e^z)}j(z)\)，其中 \(j\) 为指数坐标的 Haar 密度，\(\kappa=b_0\beta\) 或 \(b_0\beta'\)。价格 Hessian 在零点等于 \(I\)，\(j\) 在零点光滑正且取逆对称，故两种负对数密度在闭球的 Hessian 都至少 \(c\beta I\)。由 (309) 常数可依 \(b_0\)。对任意多个这样的独立噪声，在乘积球的平直对数坐标，任一实光滑函数 \(f\) 的梯度范数上端为 \(\mathcal L\) 时有
\[
             \Pr(|f-E f|>t)\le
                        2\exp(-c\beta t^2/\mathcal L^2).
                                                                    \tag{319}
\]
证明用 [ENTROPY (265)](../bulk-loop61/ENTROPY.md) 代 \(e^{sf}\)，令 \(a(s)=\log E e^{sf}\)，得 \(sa'(s)-a(s)\le C s^2\mathcal L^2/\beta\)，积分 \(a(s)/s\) 后优化 Chernoff 参数即可。对负向取 \(-f\)。Lie 值函数按固定正交基取并集。常数函数则无偏差。此页所用各函数都在稍大的开球内光滑。

## 2　中间噪声

给定原切片 \(A\)，视
\[
                     n\mapsto {\cal Z}_i(\widehat P(nQ(e^A)))
\]
为第一步噪声函数。它在输入对数坐标中的 Lipschitz 上端为
\[
                      {\cal L}_1\le C K\sqrt\beta/L' .              \tag{320}
\]
先对任意输出表作速度变分。每条轴序闭路包含 \(O(w)\) 个有向步，每步速度模至多全表的二范数。酉乘积和正交投影不放大单次插入。由 \(\sum_e|B_w(e)|\le Cw^2m_w\) 和 \(m_w\asymp w^3\)，(316) 对输出表的导数范数至多 \(C K\sqrt\beta\)。对第二预测取 (313) 的最后一式，其二范数至多 \((1+C Kd_2)/L'\)。由 \(\log n\) 到 \(nQ\) 的微分范数至多一。合并得 (320)。

这里使用的是经实际站点群元 \(p_s\) 修正的 \(\widehat P\)。原始 \(P\) 的角点站运动可能对 Lie 向量本身有显著旋转。只在规范不变测试上形式扣除它不足以控制向量均值。修正规范将这一点落实在 \(Z_i\) 的定义里。由 (319)，该向量到 \(Z_i(A)\) 的偏差超过 \(\eta/3\) 的概率至多 \(C\exp(-c\eta^2(L')^2/K^2)\)。

## 3　最终噪声

给定 \(A,n\)，对 \(W\) 在各受检点按 \(p_s^{-1}\) 取输出规范。对任一测试根，规范变换只共轭其 \({\cal Z}_i\)，模不动。此时观测可按 \(F=m\,\widehat P\) 计算，给定 \(A,n\) 后 \(m\) 仍有原第二步的乘积小球条件律。以下比较是在这一共同代表内完成。

令 \(z_e=\log m_e\)，在 \(|z_e|\le r_\beta\) 上逐根对 \(z\mapsto{\cal Z}_i(e^z\widehat P)\) 求导。若各个 \(\widehat P_e\) 及 \(e^{z_e}\) 全取一，(316) 的导数为
\[
              u\longmapsto
         \frac{K\sqrt\beta}{m_w^2}\sum_e B_w(e)u_e .
\]
树增量在与 \(B_w\) 配对时精确消去。任一当前点的角距至多 \(C(d_2+r_\beta)\)。对每条长 \(O(w)\) 的走线，先把所有路径因子与指数微分换到恒等，误差至多 \(C w^2(d_2+r_\beta)\|u\|_\infty\)。因此
\[
 \begin{split}
   {\cal L}_2
   &\le C K\sqrt\beta
            \big(m_w^{-1}+w(d_2+r_\beta)\big)
                        \le C\sqrt\beta\,K^{-1/16},\\
   \left| E_m {\cal Z}_i(m\widehat P)
                           -{\cal Z}_i(\widehat P)\right|
   &\le C K\sqrt\beta\, w r_\beta^2=o(\eta).
 \end{split}                                                       \tag{321}
\]
第一式用 (312) 及 \(w^3\asymp K^{17/16}\)。第二式将固定 \(\widehat P\) 的函数沿 \(e^{t z}\widehat P\) 展开，所有一次项因 \(E z_e=0\) 消失。每条路径的二阶上端为 \(Cw^2 r_\beta^2\)，即使同一根边被重复经过也成立。乘 (316) 的绝对系数和至多 \(C K\sqrt\beta/w\) 即得。

对最终噪声用 (319) 及 (321)，偏差超过 \(\eta/3\) 的概率至多 \(C e^{-c K^{1/16}}\)。该上端对球内每个第一步噪声一致。按条件期望再积分，使用模长的三角不等式及 (320) 给出的误差。因 \(L'\ge2^{K^2}\)，第一步的费用更小。对本盒的 \(q\) 个中心取并集，最后恢复未限制的两步真抽样，即得 (318)。
