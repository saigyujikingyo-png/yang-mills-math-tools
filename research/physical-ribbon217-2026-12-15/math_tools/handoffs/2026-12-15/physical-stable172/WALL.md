# 稀疏壁上选择平移、内点读数及前缀符号

NV34–38。此页是 [NV3](README.md) 向本轮 [ES1–16](../physical-spin172/FRAME.md) 与 [ES17–33](../physical-spin172/SPIN.md) 的独立接口。只用后两页具体列出的局部构造。下文 \(r,d,\epsilon,p,K,D_0\) 取 ES1 的含义，尤其 \(r=\lceil\beta^{1/80}\rceil,\ D_0=\beta^{-1/200}L^3\)。\(W\) 表稀疏点壁。\(B_\beta\) 仍取 NV2。结论针对证明中辅助变量的选取，不改变双份原核或真实总作用。

## 1　把平移平均改为有界光滑概率

对两份试验点规 \(h=(h_1,h_2)\) 定义
\[
 H_*(X,h)=\sum_{e,j}(1+\beta|(h_j\cdot U_j)_e-1|^2)^{3/2},
 \qquad \lambda_X(dh)=e^{-H_*(X,h)}dh\Big/\!\int e^{-H_*(X,k)}dk .
\]
由 NV3 逐份及 [NV31](AUDIT.md) 的小球与整树证明，\(\Pr_{\mu,\lambda}\{H_*>A V\}\le e^{-cV/B_\beta}\)。只在证明中使用此 \(h\)，最终对它积分。按 ES1 在商格选定一张疏网，\(\alpha\) 遍历其全体平移，\(E_\alpha\) 暂指均匀平均，\(W_\alpha\) 为其点壁。每条边属于壁边集的平移比例至多 \(C_0/r\)，因至少一个坐标需落在分点。设 \(H_\alpha(X,h)\) 为 \(H_*\) 的壁边部分，则
\[
 E_\alpha H_\alpha(X,h)\le C_0 H_*(X,h)/r,\qquad
 H_*(X,h)\le A V\ \Longrightarrow\
     \Pr_\alpha\{H_\alpha\le2C_0 A V/r\}\ge1/2 . \tag{NV34}
\]
取光滑 \(0\le\theta_\alpha\le1\)，在 \(H_\alpha\le2C_0 A V/r\) 上为一，到 \(4C_0 A V/r\) 为零。令 \(s=E_\alpha\theta_\alpha\)，光滑 \(0\le\phi\le1\) 在 \(s\le1/4\) 为零，在 \(s\ge1/2\) 为一，定义
\[
 P_\alpha(X,h)=1-\phi(s)+\phi(s)\theta_\alpha/s,\qquad
 \pi_\alpha(X)=\int P_\alpha(X,h)\lambda_X(dh).
 \tag{NV35}
\]
在 \(s\le1/4\) 第二项按零。\(\pi_\alpha\) 相对均匀平移为概率密度，处处在 \([0,4]\)，关于原场任意指定有限阶导数至多为 \(V,\beta\) 的固定多项式。确实可在积分中导 \(P_\alpha\) 及 \(\lambda_X\)，后者的导数由同一密度乘多项式控制。变换后用于上界时直接估这一个因子，不在输出重新抽一份试验。若导数打到 \(\pi_\alpha\)，无需 \(\pi_\alpha\) 的对数导数或下界。

按 \(\pi_\alpha(X)\) 取一次网，等价于先抽 \(h\) 再按 \(P_\alpha(X,h)\) 取网。仍按 ES3 给定原场和网抽壁规 \(g_W\)。在 \(H_*\le AV\) 时，所选网必有 \(H_\alpha(X,h)\le4C_0AV/r\)。按 ES5 的壁图生成树及小球积分，\(H_\alpha(X,g_W)>A'V/r\) 的条件尾至多 \(e^{-cV/r}\)。故在这一扩充律下
\[
 \Pr\{H_*(X,h)>AV\ \text{或}\
       H_\alpha(X,h)+H_\alpha(X,g_W)>C V/r\}\le e^{-cV/B_\beta}.
 \tag{NV36}
\]
原来只用一份独立均匀平移作 Markov，会额外留下 \(O(1/K)\)。这里以 \(h\) 代 ES10 的试验 \(g_*\)，它与网相关，ES11 的延拓逐场成立，不要求独立。只要最终代价和截断只读 \(X,\alpha,g,l\)，即可消去试验 \(h\)。

## 2　内点高斯只需截到盒支持半径

令 \(A_C\) 如 ES9，\(T_C\) 如 ES10，置 \(a_C=\min(A_C,\beta\epsilon^2)\)。ES13 在扩大固定常数后可把两处 \(A_C\) 都换成 \(a_C\)。失败时下端只用 \(c\beta\epsilon^2\)，成功时支持给 \(\beta\|Z_C\|_2^2\le\beta\epsilon^2\)。这个截小仅用于估计，不改变 ES8 的分支概率。

在给定原场、网及壁规后，各盒的辅助高斯可独立抽取。令 \(M_0=(\beta\epsilon^2)^{3/2}\)。\(0\le a_C^{3/2}\le M_0\)，条件均值至多 \(C r^6\)，盒数至多 \(C V/r^4\)。用弦上界 \(e^x\le1+(e-1)x\) 于 \(0\le x\le1\)，得
\[
 \Pr\Big\{\sum_C a_C^{3/2}>C' V r^2\ \Big|\ X,\alpha,g_W\Big\}
                  \le e^{-cV r^2/M_0}. \tag{NV37}
\]
右端小于 \(e^{-cV/B_\beta}\)。这一步对未截的 \(A_C^{3/2}\) 直接取正指数矩会发散。由 NV36 及 ES15 前的确定性 Hölder 计数，除 \(e^{-cV/B_\beta}\) 的质量，
\(\sum_C (T_C+a_C+r^4)^{3/2}\le C V r^2\)。盒内边三次和的系数为 \(O(r^2)\)，壁边的系数为 \(O(r^3)\)，后者乘 NV36 的 \(V/r\) 正足够。ES16 指数仍为 \(-33/1600\)，故 ES15 的阈值可取 \(CV\)，即使照 ES1 保留 \(K\) 也成立。读取截断时用 ES14 的实际分支及点规，不读 \(a_C,h\)。

## 3　符号好集直接归一

对每个固定网，取 [ES23–24](../physical-spin172/SPIN.md) 的**所有可能离散前缀**，包括所有切法。对每类 \(\mathcal L\) 取光滑截断，在 \(|\mathcal L|\le D_0\) 为一，\(|\mathcal L|\ge2D_0\) 为零。令 \(\Psi(X,g,\sigma)\) 是这些因子的乘积。按独立公平符号的原平均，ES24 给一致的 \(E_\sigma\Psi\ge1/2\)，因为总项数至多 \(e^{C(1+\log L)^2}\)，而 \(D_0^2/(\beta^2 H^4 d L^3)\gg (1+\log L)^2\)。因此在证明开始时将整个行程的符号密度取为
\[
          \frac{\Psi(X,g,\sigma)}{E_\sigma\Psi(X,g,\sigma)}
          \ \in[0,2],\qquad
 \Pr\{\text{ES15 的光滑总截断不等于一}\}
                  \le e^{-c V/B_\beta}. \tag{NV38}
\]
符号平均精确为一，ES15 不读符号。截断的导数及逆分母的固定阶导数至多 \(e^{C_j(1+\log L)^2}\)。与 NV35 一样可在输出估计前按绝对上端去掉。导数的支撑闭包仍满足每个前缀的 \(2D_0\) 限制。这里 \(\mathcal L\) 用 ES23 的光滑延拓，不读任何盒分支，前缀名单对给定几何固定。若只按已发生的自适应前缀归一，分母可能依赖先前选择，便失去这一结论。

以上给 ES2、ES5、ES15 和 ES24 四处的起点质量。传递条件是后段可在所选网与符号**固定**时逐项作换元，并在绝对上端中以均匀平均结算，不能要求偏置后的符号仍独立，也不能取其密度的倒数。NV38 本身不证明 ES31–33 或总能补偿后的雅可比、壁规输出积分及路径导数估计。
