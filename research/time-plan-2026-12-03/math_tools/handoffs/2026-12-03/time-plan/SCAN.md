# 同波分母和有限扫描

## 1　原始读数

沿用 [SEVEN](SEVEN.md)，或取 [WINDOW](WINDOW.md) 中的 $u=v_j$。令 $\ell=G-v_j$，G 可为任一只读过去和中央的试词。若 $w=\sum_i a_i P^{n+i}v$，同一时间真空的实配对为
\[
 \begin{split}
 W&=\sum_{i,h}a_i a_h c_{2n+i+h},\qquad
 S=E[G^2]-2E[Gv_j]+c_0,\\
 a&=\langle\ell,w\rangle
     =E[(G-v_{-j})\sum_i a_i v_{n+i}],\qquad U\ge\|K\ell\|^2 .
 \end{split}                                                       \tag{1}
\]
负臂只在 a 的这处替换。S 中仍是正臂，K 作用在原 $\ell$ 上。复系数保留完整共轭项。不能把 W 换成原时间片随机变量组合的等时平方。取 $S,W>0$，令 $r=|a|/\sqrt{SW}$，$u=\min(1,U/S)$。用两个正交分量分别作 Cauchy，若 $v=V_{\mathcal B}(w)/W$，$z=\|K\ell\|^2/S$，则
\[
 r\le\sqrt{(1-z)v}+\sqrt{z(1-v)},\qquad
 v\ge \left[r\sqrt{1-u}-\sqrt{(1-r^2)u}\right]_+^2 .               \tag{2}
\]
用两单位向量的夹角即得，下端为正需要 $r^2>u$。较简单的下端为 $[|a|-\sqrt{UW}]_+^2/(SW)$。若独立训练了多词组合，冻结后先合成 $\ell$ 再计费。多词成本可做 Gram，含原场异边及跨片交叉，不能只取对角。公式只需原场同一时距表和有限块扫描。

## 2　扫描深度

给定真实外部，从条件平稳的同一个内部状态出发。令 B 为放开的空间链接总数，一次逐边热浴正扫 S₀ 的反向为 $S_0^*$，用 $T=S_0^* S_0$。T 是条件正自伴收缩，保留 K。原 Wilson 单边最多六张面，给定其余后密度相对 Haar 至少 $e^{-12\beta}$，整个 B 边条件密度至多 $e^{12\beta B}$。因此 $S_0\ge\alpha K$ 按概率核比较，$\alpha=e^{-24\beta B}$。在条件中心化空间 $\|S_0\|\le1-\alpha$，$T\preceq (1-\alpha)I$。于是
\[
 0\le U_j-\|K\ell\|^2\le(1-\alpha)^j S,\qquad
 U_j=\langle\ell,T^j\ell\rangle .                                   \tag{3}
\]
$U_j$ 是真条件平稳起点和第 j 个组合扫终点的原交乘。没有平稳起点不得沿用。若已有 $\|K\ell\|\le\epsilon$，取
\[
 j=\left\lceil\alpha^{-1}[\log(S_{\rm up}/\epsilon^2)]_+\right\rceil,
 \qquad S_{\rm up}\ge S ,
\]
即有 $U_j\le 2\epsilon^2$。对固定 β、固定列数，前两稿的 $\log(S_{\rm up}/\epsilon^2)=o(n)$，故所需扫数为 $o(n)$。这描述**额外局部校正**的长度。原分母和响应仍需最长 $2(n+k-1)$ 步真实配对，独立样本精度未估计。七边例 B=14，两档 $\alpha$ 约为 $10^{-336}$、$10^{-366}$，最坏保证不宜直接用来排生产。

## 3　同路径的短扫多项式

任取实多项式 $p(1)=1$，可取
\[
 U[p]=\sum_{i,h}p_i p_h U_{i+h}=\|p(T)\ell\|^2\ge\|K\ell\|^2.
\]
同一条真实路径每个滞后可复用，不能把同路径第 i、h 步的乘积当作 $U_{i+h}$。后者通常读到 $U_{|i-h|}$。从共同起点分出两条独立条件臂，各自求带符号和后交乘也正确。取
\[
 p_d(x)=\frac{T_d(2x/(1-\alpha)-1)}
                  {T_d((1+\alpha)/(1-\alpha))}
\]
时 $0\le U[p_d]-\|K\ell\|^2\le 4 e^{-4d\sqrt\alpha}S$，因为 $\operatorname{arcosh}((1+\alpha)/(1-\alpha))=2\operatorname{artanh}\sqrt\alpha\ge2\sqrt\alpha$。这将最坏的深度系数改为 $\alpha^{-1/2}$ 的量级，但高次系数会放大估计噪声。用误差区间时逐项按符号，另付整链联合误差。

[scan.py](scan.py) 对有两个外部值的真条件四点模型逐项复算。包括单向扫非自伴、组合扫、同路径与分臂、角度、回拉交叉、错误分母和错误负臂对照。它不提供真实 Wilson 样本。
