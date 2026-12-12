# 单连通紧简单群的首返及两类中心步

承接 [OUTER (A16)–(A17)](OUTER.md)，记原全边转移为 \(B=B_h\)，\(\lambda_0\) 和 \(\psi\) 为其严格正首值和首向量。它们也是真实 Gauss 投影后的真空量。对任一非平凡中心特征标 \(\chi=\prod_i\chi_i\)，\(\lambda_\chi\) 表对应物理等型的首值。以下的 \(P\) 仍为 \(L,1+|\log h|\) 的可变多项式。中心平坦井标号为 \(Z(G)^3\)，各井不交，由 [ROOTS (1019)](../small-flat71/ROOTS.md) 的整圈比较可知。

## 1　井外消元

用集合下标表示压缩，定义
\[
      {\cal R}=B_{{\cal B}{\cal B}}+
              B_{{\cal B}{\cal O}}(\lambda_0-B_{{\cal O}{\cal O}})^{-1}
                                        B_{{\cal O}{\cal B}} .       \tag{A25}
\]
对每个 \(i,J\)，有
\[
  \|(\lambda_0-1_{\cal O}K_\pm 1_{\cal O})^{-1}\|_{\cal O}
                          \le C\Lambda^{-1}h^{-7/10}
\]
由 (A17) 及 \(P\kappa^2=o(h^{7/10})\) 直接得到。对固定 \(h\)，乘 \(e^{\pm\phi/h}\) 有界可逆，故 \(B_{{\cal O}{\cal O}}\) 与此有向压缩相似。它自伴，其谱半径等于范数，因而也小于 \(\lambda_0\)。这保证 (A25) 的逆存在且有非负的 Neumann 展开。每一项只在共同补空间中传播，第一次碰到任何一口井即停止。无需在目标以外的中心附近另选相位。

若两井 \(a,b\) 的相对标号 \(b a^{-1}\) 在指定轴 \(i\) 上是 \(z=\exp(2\pi J)\ne1\)，则
\[
   \boxed{\quad
     \|1_{{\cal B}_b}{\cal R}1_{{\cal B}_a}\|
         \le \exp\!\left(\frac{-A_{i,J}+P h^{7/10}}h\right).
   \quad}                                                            \tag{A26}
\]
证明时先把两井同时乘以 \(a^{-1}\) 对应的中心缝。它保持真实转移和井的定义，将两井换成 \({\cal B}_1\) 与 \({\cal B}_{ba^{-1}}\)。在该中心规范下对 (A25) 用 \(e^{\phi/h}\) 共轭。由逆的上端和全核 \(\|K_+\|\le e^P\)，共轭后的首返范数至多 \(e^P h^{-7/10}\)，已把 \(\Lambda^{-1}\le e^{CV}\) 计入。由井的定义，单位井内每条轴圈距单位至多 \(P r_0\)，目标井内距 \(z\) 至多 \(P r_0\)。在两中心处 \(a(g)\) 的值为 \(0\) 和 \(A_{i,J}\)，见 [SLOPES (A8),(A15)](SLOPES.md)。沿各条短测地 \(\rho\le P r_0\)，故梯度界给
\[
       \sup_{{\cal B}_1}|\phi|+
       \sup_{{\cal B}_{ba^{-1}}}|\phi-A_{i,J}|
                     \le P r_0^{3/2}=P h^{7/10}.
\]
还原两侧乘子得到 (A26)，其中 \(h(P+|\log h|)\) 已在余项内。证明不约束 \(ba^{-1}\) 的另两根中心标号。

## 2　取物理特征标

在各井上取 \(v_{{\cal B}_a}=\overline{\chi(a)}\psi_{{\cal B}_a}\)，在补空间上取
\(v_{\cal O}=(\lambda_0-B_{{\cal O}{\cal O}})^{-1}B_{{\cal O}{\cal B}}v_{\cal B}\)。
因所有集合和核都与站点规变相容，且全部井按中心平移置换，\(v\) 是所求物理扇区的向量。由块乘法和真空方程
\[
  {\cal R}\psi_{\cal B}=\lambda_0\psi_{\cal B},\qquad
  \langle v,(\lambda_0-B)v\rangle
       =\langle v_{\cal B},(\lambda_0-{\cal R})v_{\cal B}\rangle
       =\frac12\sum_{a,b}|\chi(a)-\chi(b)|^2
           \langle\psi_{{\cal B}_b},{\cal R}\psi_{{\cal B}_a}\rangle .
\]
各项为非负实数。只要 \(\chi(a)\ne\chi(b)\)，就存在一个轴 \(i\) 使 \(\chi_i((ba^{-1})_i)\ne1\)，在该轴用 (A26)。对有限个井用 Cauchy，所得整体因子至多固定常数乘 \(\|\psi_{\cal B}\|^2\)。又 \(\|v\|^2\ge\|\psi_{\cal B}\|^2>0\)，所以无需定量估井内总质量。代入 Rayleigh 商及 [SLOPES (A9)](SLOPES.md) 得
\[
 \boxed{\displaystyle
    -h\log(1-\lambda_\chi/\lambda_0)
       \ge
    \min_{\substack{i,J\\ \chi_i(\exp(2\pi J))\ne1}}
        \{S_{i,J}-\kappa(E_{\mathfrak g}-E_{\mathfrak k_J})T_i^*\}
                    -P h^{7/10}.}                                  \tag{A27}
\]
各 \(J\) 取 [CONE (A2)](CONE.md) 的标记顶点，\(\mathfrak k_J\) 是相应半单中心化子代数。上式与 [第 78 轮 SPLIT (S1)](../small-bridge78/SPLIT.md) 使用同一候选表，因为单连通群的每个非单位中心元恰有一个最短 Weyl 轨道。因此用 (S1) 给的另一向，(A27) 可写成等式加 \(O(P h^{7/10})\)。这里只处理原群单连通时的全局权，有限中心商另见 [COVER (Q1)](../spatial-centre79/COVER.md)。

## 3　\(D_l\) 的三张表

为核对同一群内不同长度可能同时参选的情形，取 \(D_l,\ l\ge4\)。按 [ORBITS 第 2 节](../small-bridge79/ORBITS.md) 的实根坐标，正根为 \(e_a-e_b,e_a+e_b\) 对 \(a<b\)，闭室满足
\[
       x_1\ge\cdots\ge x_{l-1}\ge |x_l|,\qquad
                         x_1+x_2\le2\pi .
\]
非零标记为向量顶点 \(J_v=e_1\) 和两个旋量顶点
\(J_\pm=(1,\ldots,1,\pm1)/2\)。在以长根平方二归一的根坐标中写下列和。使用实际内积时只须保留 (A8) 的共同 \(c_i\)。

| 标记 | \(r(g)/(2c_i)\) | \(Q\) | \(\mathfrak k_J\) |
|---|---|---|---|
| \(v\) | \(\sum_{b>1}\{\ell(x_1-x_b)+\ell(x_1+x_b)\}\) | \(4(l-1)\) | \(D_{l-1}\) |
| \(+\) | \(\sum_{a<b}\ell(x_a+x_b)\) | \(l(l-1)\) | \(A_{l-1}\) |
| \(-\) | \(\sum_{a<b<l}\ell(x_a+x_b)+\sum_{a<l}\ell(x_a-x_l)\) | \(l(l-1)\) | \(A_{l-1}\) |

每一行的 \(\ell\) 取该行自己的 \(p\)。由 (A11)，把各行分别除以本行的 \(A_{i,J}\)，在三个非单位中心处的值依列 \(v,+,-\) 为
\[
         \begin{pmatrix}
              1&1/2&1/2\\
             2/l&1&(l-2)/l\\
             2/l&(l-2)/l&1
         \end{pmatrix}.                                             \tag{A28}
\]
例如两个旋量顶点的正向跨根交集恰为 \(\{e_a+e_b:a<b<l\}\)。每张权都在全部其他中心的平台上局部常值，(A25) 的共同井集合正用于此处。\(x_l=0\) 不是一张额外的仿射根壁，三份表达式在那里按原实角直接读取。\(x_{l-1}=\pm x_l\) 的两张分支壁对旋量权各有一张是标记壁，另一张是内部壁。前者和 \(x_1+x_2=2\pi\) 的仿射壁由 (A4) 把非中心点送入有余量的平滑区。后者在分离区内按 (A14) 光滑通过。

令
\[
    J_i^{\rm act}=c_i\int_0^{2\pi}\sqrt{2\Phi_i(u)}\,du.
\]
\(D_4\) 三个 \(Q\) 相同，其半单度量也等距。\(l>4\) 时，若该轴检测向量中心，则同轴向量行优先。因为较大的 \(Q\) 在同一轴多出至少 \(1/P\) 的作用，\(\kappa P=o(1/P)\)。若轴特征标非平凡且在向量中心取一，则两个旋量中心都被检测，使用相同的旋量能量差。由 [第 76 轮 ORDER (O5)](../small-coulomb76/ORDER.md)，在每个相同 \(Q\) 的组内只保留最长被检测轴即可。对不同组仍需保留最多两个数
\[
        Q J_i^{\rm act}-\kappa(E_{\mathfrak g}-E_{\mathfrak k_J})T_i^*
\]
一起取小。特别在两种组别都出现时，不把最长轴与最短中心步从不同的组分别抽出再相乘。(A27) 是逐对井、逐候选选择权的上端，不需要假设两组真实格作用有统一间距。

## 4　同一份权在全部中心的误差

固定 \(i,J,\ell\) 以及由它们构造的单一 \(\phi\)，不随下式的 \(\epsilon\) 改变。令 \(U^\epsilon\) 为 [ROOTS (1019)](../small-flat71/ROOTS.md) 的中心缝表，\(\epsilon_i=\exp(2\pi J_{\epsilon_i})\)，若 \(\epsilon_i=1\) 取 \(J_{\epsilon_i}=0\)。对**每张原空间表** \(X\) 和任一 \(\epsilon\in Z(G)^3\)，有
\[
 \boxed{\quad
 \begin{split}
 \phi(U^\epsilon)&=c_i\ell(2\pi)C_{\rm ad}
                    \langle J,J_{\epsilon_i}\rangle,\\
 |\phi(X)-\phi(U^\epsilon)|&\le P(L)\,d_\epsilon(X)^{3/2}.
 \end{split}\quad}                                                  \tag{A29}
\]
这里 \(P(L)\) 不含 \(|\log h|\)，无需另付 \(h^{7/10}\)。第一式来自 (A11) 和 (A15)。由 \(d_\epsilon\) 的极小规变及弦长与测地距的全局等价，每根 \(i\) 轴平行圈距中心 \(\epsilon_i\) 都至多 \(C d_\epsilon(X)\)。确实逐边只付 \(C d_\epsilon(X)/m\)，且到中心的距离不受圈基点共轭影响。对每圈与此中心之间任一最短群测地，沿途的 \(\rho\le C d_\epsilon(X)\)，由 (A1) 即得。沿测地积分 (A15) 的梯度界，再对全部圈取平均，证明第二式。(A15) 的一阶界只使用 (A7) 的 \(|w|\le P(L)\sqrt d\)、闭室 Lipschitz 性及变半径卷积的一阶估计，所以其常数可取仅含 \(L\) 的多项式。

同样的论证还给
\[
    |\phi(X)-\phi(Y)|\le
       P(L)\big(\sqrt{d_\epsilon(X)}
                   +\sqrt{\operatorname{dist}(X,Y)}\big)
                            \operatorname{dist}(X,Y).
\]
这里只要每条轴圈的端点距离不超过 \(P(L)\operatorname{dist}(X,Y)\)，其余仍按群上测地逐圈积分。两式允许 \(\epsilon_i\) 与当前目标顶点完全无关。
