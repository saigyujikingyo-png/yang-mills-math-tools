# 同一七边内的振荡读数

本稿接续[两面窄切口](../spectral-interval/PAIR.md)。两个同起点的磁面半迹 t,u、源 \(v=\mathrm{sgn}(t-u)\)、原正转移 P 与上稿相同。取两档 \(\beta=2.299188,2.510363\)。使用已由[相邻片正积分 (11)](../corner-team/seed20-proof.md)支付的 \(C(1)=\langle v,Pv\rangle\ge a=4\cdot10^{-9}\)。所有分母与配对均为原时间真空。下端是保守的推导，未作抽样。

## 1　把区间放宽一亿倍

固定 \(\delta=1/1000,\ b=49/50\)。取
\[
 \psi(s)=-\sin(16\arccos s)\ {\bf1}_{[-1,1]}(s),\qquad
 h(t,u)={\bf1}_{|u|\le b}\psi((t-u)/\delta),\qquad
 h_o=(h(t,u)-h(u,t))/2 .
\]
域外定义零。置 \(\alpha=E[vh_o],\ g=\alpha v-h_o,\ r=Pv-C(1)v\)。仅用 \((t,u)\) 可读出新方向。由交换奇性，g 正交于旧的全部 \(\sigma(v)\) 读数。则
\[
 \boxed{\quad
 \|\Pi_{\mathrm{span}(g)}r\|^2>10^{-38}\quad
 \text{在所有空间立方周期至少 4 的时间真空成立}.\quad}              \tag{1}
\]
在无限格平移不变态用额外的斜反射，右端提高为 \(5\cdot10^{-25}\)。因 \(\|r\|^2\le1\)，这些也是相对取回份额的严格下端。没有对普通有限环面使用斜反射。

## 2　一根私有边的条件积分

取第一面上不在第二面内的一条边。给定余下全部原场，u 固定，第一面半迹 t 是球面一个实坐标。沿余下方向 \(\omega\in S^2\) 分解，条件密度相对 \(dt\,d\omega\)（后一项为归一面积）为
\[
 F(t)=\frac{2\sqrt{1-t^2}}{\pi Z(|H|)}
       \exp(H_0 t+H_\perp\cdot\omega\sqrt{1-t^2}),\qquad |H|\le6\beta<16 .
\]
F 依赖所给外部和 \(\omega\)。置 \(T=E_{\rm ext}\int{\bf1}_{|u|\le b}F(u)\,d\omega\)。这只在证明中使用，试词不需要读 H。

在 \(|u|\le b\) 时，\(|t-u|\le.001\) 的实段上有
\[
 |(\log F)'|\le |t|/(1-t^2)+16/\sqrt{1-t^2}<120 .
\]
在复盘 \(|z-u|\le.01\) 上取正实支延拓，\(|z|\le.99\)，故 \(|(\sqrt{1-z^2})'|\le .99/\sqrt{1-.99^2}<7.1\)。根号项改变不超过 .071，根号比模至多 \(1+.071/\sqrt{1-b^2}<1.4\)，指数实部之差至多 \(16(.01+.071)<1.3\)。因此 \(|F(z)|\le8 F(u)\)。Cauchy 估计给实小段上十四次 Taylor 余项
\[
             |F(u+\delta s)-P_{14}(s)|\le 8\cdot10^{-15} F(u)/(1-.1).
\]
升阶不需要数值拟合。

换元 \(s=\cos\theta\)，由
\(2\sin(16\theta)\sin\theta=\cos(15\theta)-\cos(17\theta)\)，\(\psi\) 正交于 Lebesgue 下全部十四次及以下多项式。所以对不读所选边、绝对值不超过一的任意 Y，
\[
                 |E[hY]|\le 2\cdot10^{-14}\delta T .                   \tag{2}
\]
另一方面 \(K(x)=\int_x^1\psi(s)ds\) 满足 \(K(0)=16/255,\ |K(x)|\le16/255\) 于 \([0,1]\)。两半分别积分分部，\(s\mapsto F(u\pm\delta s)\) 在 \([0,1]\) 的总变差不超过 \(.12 e^{.12}F(u)<.14 F(u)\)。故
\[
 E[vh]\ge2(16/255)(1-.14)\delta T>\delta T/10,\qquad
 E[h^2]\le\Pr(|u|\le b,|t-u|\le\delta)\le 3\delta T .               \tag{3}
\]
时间一步取 Y 为第 1 片的 v。交换 x,y 保持原律，v 与该 Y 同时变号，故将 h 换成 \(h_o\) 后这两项线性配对不变，成本不增。由此 \((g,r)\ge a\delta T/20\)，且 \(\|g\|^2\le3\delta T\)，得到
\[
              \|\Pi_{\mathrm{span}(g)}r\|^2\ge a^2\delta T/1200 .       \tag{4}
\]
与上稿一样，加入 v 后得到整个两列 \((v,Pv)\) 的最坏相对取回份额下端。

## 3　空间体积和无限格

给定第二面的其余边，其私有边密度相对 Haar 至多 \(\kappa(6\beta)<76\)，由[原有理级数](../corner-team/seed20-proof.py)给出。故
\[
 \Pr(|u|>b)\le76\cdot\frac{8\sqrt2}{3\pi}(1-b)^{3/2}<1/2 .
\]
在中心区 \(F(u)\ge(2/\pi)\sqrt{1-b^2}\, e^{-12\beta}> e^{-31}/10\)，于是 \(T>e^{-31}/20>10^{-15}\)，给 (1)。

无限格中，第一面完全在 \(x-y\ge0\)，第二面是其斜镜像，共同 z 边在固定面上。把 \([-b,b]\) 分为 1960 个宽度 \(\delta\) 的不交区间（端点为零测）。由[指定态斜反射正性](../mirror-state/DIAGONAL.md)逐个对中心化指标取平方，
\[
 3\delta T\ge\sum_j\Pr(t,u\in I_j)
 \ge\sum_j\Pr(u\in I_j)^2>1/(4\cdot1960)>1/8000 .
\]
代回 (4) 得无限格数值。

同一机制可用任意偶数频率 \(M\ge2\)，取 \((-1)^{M/2+1}\sin(M\arccos s)\)。保留因子 \(M/(M^2-1)\)，消去至 \(M-2\) 次。若第二列改为 \(P^kv\)，(2) 中余项按 \(10^{-(M-1)}\) 降低，选频率可补偿 \(C(k)\) 很小。第一列始终是 v，不能由此宣称在两列均传播至晚阶时仍有此下端。

## 复核

    OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-03/spectral-cut/check.py --full --lean

本补件以有理数核对圆盘、导数、余项、角频率正交与两个下端。不把程序或上游的 Lean 标量核验当作解析证明的形式化。
