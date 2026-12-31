# 条件尾与指定真空相的低正能

沿 [TOWER](TOWER.md)、[VACUA](VACUA.md)、[RATES](RATES.md)。固定同一原构造的任一联合提取。对每个 \(\lambda\in\Omega\)，写 \(\xi=\Phi(\lambda)\)，物理质量阈值记
\[
 \Delta_\xi=\inf\operatorname{supp}(H_\xi|_{\mathbf1_{\{H_\xi>0\}}\mathcal H_\xi}),
 \qquad \inf\varnothing=+\infty .
\]
这里指物理哈密顿量在正能谱空间的谱下确界，允许它为零。下文全部上端都可在各个固定的 \(G.\mathrm{Simple}\) 和该构造指定的轨道上使用，不要求它们跨群统一。

## 1　逐原像的导数代价

对任一实的单层柱函数 \(V\)，\(|V|\le1\)，读取锥严格在正半空间。令 \(\eta_\lambda\) 为 (B6) 后的反射谱测度，
\(q_\lambda(t)=\int(-\log z)z^t\,d\eta_\lambda(z)\)，\(t>0\)，零点按连续延拓。给定整数 \(s\ge3,\ u=s+2\)，取 [ROWS](ROWS.md) 的整数 \(H\)，仅由 \(s\) 和 \(V\) 的支集、层级决定，\(H\le C_V(1+s)\)。则
\[
 \boxed{\qquad q_\lambda(s+2)^2\le C H^3 d_\lambda(s)
                  \qquad(\lambda\in\Omega).\qquad}                \tag{B31}
\]

证明。对 [WEIGHT](WEIGHT.md) 的任意标志 \(e\) 取该文 \(X\)，并按 [ROWS](ROWS.md) 取 \(C\) 和 \(B_u\)。将 [B19](MOVES.md) 除以 \(R^6\)，信息与二矩各除一个 \(R^3\)。正侧附加种子保留在共同读数中也可。若先将正侧读数按原格作条件期望，则 \(F\) 不变，二矩由 Jensen 只会变小，因为过去、未来的种子锥不交。顺次取 \(N,R,L,h\) 的极限，按 (B23)、(B27)、(B30) 得
\[
    \left(\int p_\lambda q_\lambda(s+2)\,d\alpha\right)^2
       \le C H^3
       \left(\int p_\lambda d_\lambda(s)\,d\alpha\right)
       \left(\int p_\lambda\,d\alpha\right),\qquad p_\lambda=\lambda e .
                                                                    \tag{B32}
\]
右端标志出现两次，常数与标志及其稀有程度无关。远弧的 \(O(R^2)\) 在取 \(R\) 极限时已消失。

对 \(\Omega\) 上任意 Borel 集 \(B\)，分解的相应不变事件指示量在 \(L^1(\mu)\) 中可由 \(0\le e\le1\) 的连续有限窗近似。将每个 \(e\) 平移进严格的过去，\(\lambda e\) 不变。取条件期望是 \(L^1\) 压缩，故 (B32) 对 \(p_\lambda=\mathbf1_B(\lambda)\) 也成立。固定给定的 \(\lambda_0\)，取其缩小的开球，概率每次都为正。两端同除以球概率的平方，利用 (B17) 后的连续性及反射谱测度的弱连续性，即给出 (B31)。从未给定一个概率为零的单相事件，也未令标志随有限环面共同变化。

## 2　直接用于所有指定相的单列判据

若 \(\mathbf1_{(0,g)}(H_\xi)\ne0\)，则对**每个**原像 \(\Phi(\lambda)=\xi\) 有固定 \(V\) 和紧区间 \([c_1,c_2]\subset(0,g)\)，其 \(-\log z\) 在该区间内有正的反射质量 \(a_0\)，见 (B6)。故 \(q_\lambda(s+2)\ge c_1a_0e^{-c_2(s+2)}\)，(B31) 及 (B16) 给
\[
 d_\lambda(s)\ge c_{\lambda,g} e^{-2gs},\qquad
 D^\lambda_{m(s)}(s)\ge c'_{\lambda,g}e^{-2gs}
                             \quad(s\text{ 充分大}).              \tag{B33}
\]
在第一式可调小常数以覆盖全部整数 \(s\ge3\)。这里严格的 \(c_2<g\) 吸收 \(H^3\) 和固定平移。\(m(s)\) 是 (B17) 的层序。于是
\[
 \boxed{\displaystyle
 \Delta_\xi\ \ge\
       \sup_{\lambda\in\Phi^{-1}(\xi)}
          \limsup_{s\to\infty}\frac{-\log d_\lambda(s)}{2s}
      =\sup_{\lambda\in\Phi^{-1}(\xi)}
          \limsup_{s\to\infty}\frac{-\log D_{m(s)}^\lambda(s)}{2s}.} \tag{B34}
\]
用 \(-\log0=+\infty\)，上极限只沿正整数。可把其中的条件互信息换成 [RATES 末段](RATES.md) 的超指数精度有限窗，或在有限上端上求证。对于给定相，只需在某个原像上有一个正的上极限。假如对各相分别证明严格正值，所得是逐相正隙。若给出共同正下端，则有共同的隙。紧性本身不蕴含这两种量词等价。这里也没有证明反向不等式。

与先对全混合算一次 \(d(s)\) 相比，(B34) 允许一个物理相在另一些原像上有更慢的格场尾。与只作粗层遍历分解相比，(B4) 及 (B6) 要求该原像确实看得到指定的物理低正窗。(B13) 的 \(C/s^2\) 对 (B34) 的上极限只给零。下文另行研究怎样在一个有限尺度检查排除零指数的额外输入。
