# 对数以后确有常数项

固定简单紧连通群 \(G\)，固定忠实酉表示和归一实迹度量。三条空间轴长度均为整数 \(L\ge4\)。用第 71、72 轮的中性谱簇，也允许别的固定中心标号。\(t=\beta^{-1/3}\)，\(\kappa=t/L\)。本页的 \(t\) 是小参数。定义**簇平均隙**
\[
 Y_{E,F}(L,\beta)=L\left(\frac{\sum_{j\in E}\log(\Lambda/\lambda_j)}{\dim P_E}
                    -\frac{\sum_{j\in F}\log(\Lambda/\lambda_j)}{\dim P_F}\right).
\]
\(E,F\) 是慢算子 \(H\) 的两个不同固定能级。求和取第 71 轮证明存在的完整真谱簇。也可在簇内只取给定的立方等型，按该等型的总重数作平均。其等变性见 [CUBE §1](CUBE.md)，其中的谱投影论证对任一固定慢簇成立。取非平凡中心标号时，只在保该标号的对称子群内分等型。

设 \(d_L=D_L/L\)，\(\bar d=\mathscr D(1,1)\) 是 [第 72 轮](../small-shape72/AXIS.md) 的极限。则有与 \(L,\beta\) 无关的常数 \(a_{E,F},b_{E,F},c_{E,F},C_{E,F}\)，使
\[
\boxed{\begin{aligned}
 Y_{E,F}={}&(E-F)t + a_{E,F}d_L t^2
              +(b_{E,F}d_L^2+c_{E,F}/L^2)t^3\\
        &+\left[\frac{11 C_{\rm Ad}}{72\pi^2}(E-F)\log L+
              C_{E,F}+\epsilon_{E,F}(L)\right]t^4
               +O_{E,F}((1+L)^C t^5),\\
 &\epsilon_{E,F}(L)\longrightarrow0\qquad(L\to\infty).
\end{aligned}}                                                     \tag{20}
\]
这里的阶数余项沿 \(L=\beta^{o(1)}\)。也可先固定 \(L\) 取系数，再对 \(L\) 取极限。第一行的形状系数需用真实格值。

## 1　减去球均值后的格和

设 \(f\) 在动量环面上除原点外连续，近原点有
\(f(p)=|p|^{-3}b(p/|p|)+O(|p|^{-2})\)，\(b\in C^1(S^2)\)，允许有限个多项式系数同时取值。则
\[
 {\cal F}(f)=\lim_{L\to\infty}\left\{L^{-3}
       \sum_{p\ne0} f(p)-\frac{\mathbb E_{S^2}b}{2\pi^2}\log L\right\}
                                                               \tag{21}
\]
存在。动量 \(p\) 为 \(2\pi/L\) 格，周期 \(2\pi\)。取 \(\chi\) 为一份在零附近等于一、支在单位球内的光滑径向截断。减去奇部 \(\chi g\)，\(g(x)=|x|^{-3}b(x/|x|)\)。余项的 Riemann 和收敛，因为半径 \(\varepsilon\) 内的非零点按壳求和至多 \(C\varepsilon\)。奇部的有限项为
\[
 \frac1{(2\pi)^3}
 \left\{\sum_{m\in\mathbb Z^3\setminus0}
          \left(g(m)-\int_{m+Q_0}g(x)\,dx\right)
    + \int_{S^2} b(\theta)
       \left(\log\frac{2|\theta|_\infty}{2\pi}
              +\int_0^\infty
                \frac{\chi(u)-1_{u\le1}}u\,du\right)d\theta\right\},
 \qquad Q_0=[-1/2,1/2]^3.
\]
确实，缩放到单位格，格心值减单元积分一致由 \(C|m|^{-4}\) 控制，对带 \(\chi(2\pi|x|/L)\) 的乘积亦然。余下积分起点是 \(1/(2|\theta|_\infty)\)。这就证明 (21)，并给出绝对可求和的表达式。

## 2　四次算子的有限部

用 [BLOCK (1125)](../small-shape73/BLOCK.md)、[KINETIC (1116)](../small-shape73/KINETIC.md) 的 \(B_{r,E},D_3,D_4\)。置 \(W=-C_{\rm Ad}|x|^2\)，故 \(V_2=Ld_L W\)。由 [MOMENT (E28)](../small-coulomb73/MOMENT.md) 和 [PROJECT (1109)](../small-shape73/PROJECT.md) 可把 \(D_4\) 的动能矩阵写为
\[
 N_f(\zeta)-C_{\rm Ad}|\zeta|^2/48
    =V\sum_i b_i|\zeta_i|^2+\sum_{p\ne0}
           \coth\omega\,(\mathcal M_p(\zeta)/2-\Gamma_p(\zeta)).
\]
\(b_i\) 各有极限，因其唯一的格和 \(u_i\) 是有界连续延拓的 Riemann 和。后项逐动量满足 (21)，球均值为 \(C_{\rm Ad}|\zeta|^2/4\)，见 (1112)。[MAGNETIC (1119)–(1124)](../small-shape73/MAGNETIC.md) 给 \(V_4\) 的逐动量四次系数也满足 (21)，球均值为 \(5 C_{\rm Ad}Q/12\)。原点外的连续性可直接取矩阵迹，横向基的局部选取不影响结果。最后 \(\nabla Q\cdot\nabla V_2=O(L)\) 指各固定系数。由此存在常系数动能加四次势 \({\cal B}\)，使
\[
    \frac{D_4}V-\frac{C_{\rm Ad}\log L}{2\pi^2}
                          \left(\tfrac14 K+\tfrac5{12}Q\right)
                  \longrightarrow {\cal B} .                         \tag{22}
\]
这是有限阶微分算子的逐系数收敛。定义 \(R_E=(H-E)^\dagger\)，\([X]_E=P_E X P_E\) 中的 \(X\) 表示中间算子。由齐次伸缩的对易子，\([K]_E=2E I_E/3,[Q]_E=E I_E/3\)。于是
\[
\begin{split}
 \lim_{L\to\infty}\left\{\frac{B_{4,E}}V-
          \frac{11 C_{\rm Ad}}{72\pi^2}E I_E\log L\right\}
  ={}&[{\cal B}]_E+\bar d^3\left(
      [W R_E W R_E W]_E
        -\tfrac12\{[W R_E^2 W]_E,[W]_E\}\right).
\end{split}                                                         \tag{23}
\]
混合的 \(V_2,D_3\) 只给 \(O(L)/V\)，此处 \(D_3\) 未含共同标量。对右端和 \(F\) 簇的相应式取归一迹之差即得 \(C_{E,F}\)。其余三系数取 \([W]_E,-[W R_E W]_E,[D_3]_E\) 的相同迹差。[BLOCK (1126)](../small-shape73/BLOCK.md) 给真转移误差，故 (20) 证毕。整个论证不对可能接近的簇内小本征值之差作除法。
