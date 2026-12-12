# 第 70 轮　有限低频条件下的 Wilson 规范体积

本目录处理四条周期在固定正比于 \(m\) 的范围内、\(N\asymp m^4\)、\(\tau=\beta^{-1/2}\)、\(0<K_-\le m\tau\le K_+<\infty\) 的实 Wilson 盒。\(K_+\) 可以任意大，但在格极限之前固定。使用 [FOURIER](../variance62/FOURIER.md) 的实际扭转平坦图，\(b\) 按 [ASPECT (A2)–(A4)](../spatial-pressure68/ASPECT.md) 取常值背景。\(E\) 是已经去常值且横向的实边空间，\(R=\iota_E D_b^{-1/2}\)。对 \(E\) 以 \(0<\kappa<B/m\) 和 \(\kappa\ge B/m\) 划分 \(E_L,E_H\)，不会把共同中心化子的常值方向混入 \(E_L\)。

## 可直接接入的估计

1. [FP (F1)–(F6)](FP.md) 在
\[
    y=l+h,\quad l\in E_L,\quad h\in E_H,\qquad
    m\|l\|_\infty\le\delta,\quad \|h\|_8\le M\tau N^{1/8}
\]
上给出完整规范方阵的归一逆、真实常值列的相对因子 \(1+O_{a,K,M}(m^{-1})\)，以及原对数体积两次微分的上端 \(C_a\|d\|_2^2\)。先固定足够大的 \(M\)，再固定充分大 \(B\)，最后缩小 \(\delta\)。高频方向相对原作用二次型的代价至多 \(C_a K_+^2/B^2\)，可供 [TAIL (5)](../spatial-low70/TAIL.md) 的条件真律使用。该逆保留去常值后的全部顶点方向。

2. [INPUT (F7)–(F11)](INPUT.md) 给定 \(x\in E_L\)，以 \(\eta\) 为 \(E_H\) 上的标准 Gaussian，令 \(\xi=x+\eta\)，[ORDER](../spatial-third69/ORDER.md) 的实速度为 \(v\)。主方案为
\[
   w(\xi)=v(x+\eta)-v(x),\quad T_x\eta=\eta+\tau w(\xi),\qquad
   u_x=\tau R(x+T_x\eta).
\]
对应 [LOW (1)](../spatial-low70/LOW.md) 的 \(u,T_x\) 在本目录写作 \(w,T_x\)。可以对所有 \(|x|\le\epsilon_B/\tau\) 共用高频试分布截断 \(\psi\)，支撑上 \(\tau\|D_\eta w\|<1/4\)、\(\|\tau RT_x\eta\|_8<M\tau N^{1/8}/2\)，概率与梯度平方损失 \(O(e^{-cm})\)。条件速度行列式的对数为 \(O_{L^p}(\tau^2)\)。

3. [CONDITIONAL (F12)–(F17)](CONDITIONAL.md) 取
\[
      B_J(\xi)=j_b(u_x)-\tau^2 J_{b,2}(R\xi).
\]
\(j_b\) 为规范行列式和边指数 Haar 的相对对数，允许含真实末列。\(J_{b,2}\) 始终是简化列的二次式。若 \(\tau |x|\to0\)，\(B_J-N\tau^4 c_J\) 的 \(L^p\) 上端为 \(o(1+|x|^2)\)，全梯度为 \(o(1+|x|)\)，全 Hessian 为 \(o(1)\)。常数 \(c_J\) 就是 [第 69 轮 DENSITY (G8)](../pressure-ghost69/DENSITY.md) 的普通无限格密度。这一结果也允许备选速度 \(P_H v(x+\eta)\)。

4. [SHARP (F18)–(F24)](SHARP.md) 对主方案另得
\[
  \left\|\sup_{\substack{|x|\le\epsilon_B/\tau\\
                 \|\tau RT_x\eta\|_8\le M\tau N^{1/8}}}
        \frac{|B_J(\xi)-N\tau^4 c_J|+|\nabla_\xi B_J(\xi)|}{1+|x|}
             \right\|_{L^p_{\gamma_H}}\le C_{a,K,M,B,p}\tau\log(2m).
\]
在 \(|x|\le m^{11/20}\) 的整个球内，标量与全梯度均为绝对 \(o_{L^p}(1)\)，只需很粗的纯低频三次式估计。用 (F22) 的反号消去后，任意 \(|x|\le m^{1-\epsilon}\) 也成立。

## 使用边界

给定 \(x\) 后以高频 Gaussian 计矩，微分始终先对函数作，再限制到域内。这里的结果不单独控制指数积分。恢复原配分还要用 [LOW](../spatial-low70/LOW.md) 的保留项、[TAIL](../spatial-low70/TAIL.md) 的作用控制、[INTEGRAL](../spatial-low70/INTEGRAL.md) 的熵及指数可积性，以及 [COVER](../bulk-ten70/COVER.md) 的真实场覆盖和 [UNIQUE](../bulk-ten70/UNIQUE.md) 的换元重数。绝对 \(o(1)\) 的估计只针对上述体积误差，不将它用于全部作用或单独推出物理质量隙。

[来源和标准库复算](SOURCES.md) 记录了扭转散度正反对照、第四 Schatten 范数的实空间与频率求和、低频评价及两种速度下完整链式 Hessian 的有限检验。
