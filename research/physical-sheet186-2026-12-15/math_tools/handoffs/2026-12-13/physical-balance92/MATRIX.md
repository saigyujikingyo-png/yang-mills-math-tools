# 由矩阵正性自动合成下端

这是 [OPPOSITE (19)–(20)](OPPOSITE.md) 的任意有限标签版。
保留 [BLOCKS (16)](BLOCKS.md) 的全部符号。取 \(l=\|S\|_{\rm op}\)；
先在 \(l\le M\le1\) 时论证，最后与 \(M\) 取小即可。
目标是搜索若干矩阵和一个尺度 \(\tau\)，把高维隐藏变量全消去。

## 1　只需正半定约束和逐格切线

选实对称矩阵 \(A_+,A_-\succeq0\)，\(\operatorname{Tr}A_+\le1\)，
\(W=A_+-A_-\)。取 \(\tau\ge0\)。另选实对称费用 \(H\) 满足
\[
 H=-P-N,\quad P\succeq0,\quad N_{ij}\ge0,\qquad
 A_++A_-\succeq 2M\,\operatorname{diag}H_{\cdot j}\quad\text{对每一列 }j.   \tag{22}
\]
于是
\[
 l\ge \sum_{ij}p_{ij}\min_{0<e\le1}
    \{W_{ij}e/\sqrt{p_{ij}}-\tau\log e+H_{ij}(1-e^2)\}
                    -\tau c/2 .                                        \tag{23}
\]
证明。记 \(D_{ij}=p_{ij}-B_{ij}^2\)。由 (16) 去掉两个 \(T\) 对角项后是既半正定
又逐元非负的 Gram，所以
\[
 \begin{split}
 \langle H,D\rangle
 &\le2\sum_j\operatorname{Tr}(T_j\operatorname{diag}H_{\cdot j})
 \le\langle A_++A_-,lB-B^2\rangle/M\\
 &\le\langle A_+,lI-B\rangle+\langle A_-, B\rangle
 \le l-\langle W,B\rangle .
 \end{split}
\]
末行来自 \(0\preceq B\preceq lI\)。逐格最小化得 (23)。
该右端是所有参数的凹函数，加入 \(\tau\ge2H_{ij}\) 后逐格也为凸最小化。
用预定的一小批 \(e>0\) 取上截，得到搜索用的有穷半正定规划。
最后必须恢复所有 \(e\) 的下截。每一格可用搜索到的有理切点和对数向外舍入，
以切线在整段的较小端点给出下端。搜索用的有限上截本身不构成证明。

四点 (20) 是特例。取 \(A_+=xx^*, A_-=\gamma yy^*\)，
\(H=-\kappa I+\omega P_2\)，\(P_2\) 是对面平移，因 \(0\le\omega\le\kappa\)
有 \(H\preceq0\)。对任一列 \(j\)，固定向量的第 \(j,j+2\) 个坐标为 \(a,b\)，
其余坐标可任取，\(A_++A_-\) 的最小二次型为
\(\gamma(a+b)^2/(1+\gamma)\)。再对 \(a\) 取最小，(22) 恰变成
\(\omega\le(1/\kappa+2M(1+1/\gamma))^{-1}\)。

## 2　保留完整二次余量

可用下面的约束取代 (22) 的最后一项。另取实矩阵 \(G,D_1,E\)，要求
\[
   \begin{pmatrix}G&D_1\\D_1^*&E\end{pmatrix}\succeq0,\qquad
   G\succeq2\operatorname{diag}H_{\cdot j}\quad\text{对所有 }j .
\]
那么 (23) 中可将 \(W\) 换成
\(W'=W+D_1+D_1^*-M G\)，右侧再减 \(\operatorname{Tr}E\)。
确实 \(\langle H,D\rangle\le\langle G,M B-B^2\rangle\)；
在块矩阵上用 \((B,-I)\) 取迹，得
\(\langle G,B^2\rangle\ge\langle D_1+D_1^*,B\rangle-\operatorname{Tr} E\)。
两套方案可分别验算，不能把同一笔 \(D\) 的改进相加。
允许选择低秩试矩阵、群不变块或全维矩阵。

## 3　可用于厚带和末端抽样的条件

按 (18) 参考表给 (23) 的右端减去
\(e_h\sqrt{\|W\|_{HS}^2+4\max_{ij}|H_{ij}|^2}\)，用第二版时把 \(W\)
换成 \(W'\)。这是对
\(\langle W,B-B^0\rangle+\langle H,D-D^0\rangle\) 直接估计。
系数可大，必须按同一形状在细化时支付。
若 \(W_{ij}\ge0\)，对固定一格有
\[
 F(p)=\inf_{0<e\le1}\{W_{ij}e\sqrt p+p[H_{ij}(1-e^2)-\tau\log e]\}.
\]
非负乘子的平方根项凹，凹函数的下确界仍凹，故在固定参数下可将 \(p\)
换成同格任意非负无偏估计的期望外下端。若 \(W_{ij}<0\)，可先在已知
正试点对 \(\sqrt p\) 用切线上界，再乘负号。候选试矩阵不得依赖相同的估值样本，
除非对选择另有联合控制。

## 4　八份自动生成的原格证书

对 [Q8 真表](ROTOR.md) 另取三个实部全部读出的版本。
标签是 \(k=2,3\) 维二元立方。中心号翻转和坐标置换保证质量
\(p_{ij}\) 只依赖 Hamming 距离，程序逐项验证这个归约。
取 \(W,H,G,D_1,E\) 都在同一距离代数，Walsh 字符按重量分组，
第 \(j\) 组的正交投影在距离 \(h\) 的矩阵元是
\[
       2^{-k}\sum_{S\subset\{1,\dots,k\},\, |S|=j}
            (-1)^{|S\cap\{1,\dots,h\}|}.
\]
正定性在这些特征空间逐项检验，唯独
\(G-2\operatorname{diag}H_{\cdot j}\) 失去平移不变性。
全部列约束互为置换，故对第零列做一次有理消元即可。

[matrix_search.py](matrix_search.py) 给一个自动的办法。先在有限切点表上做线性规划，
对负的余量特征向量补入秩一测试，对逐格极小点及 \(E D_1 G\) 的二次约束补入切点，
重复至候选稳定。以二分选择 \(M\)。每一步只把通过
[matrix_check.py](matrix_check.py) 的下端送入下一步。搜索的上端不作证明。
最终 [dual.json](dual.json) 参数单位为 \(10^{-12}\)，独立验算器执行下列操作。

1. 取整数给出的 \(A_+,A_-,P,G,D_1\) 的各组特征值和 \(N\) 的逐格值。
   用 \(\max(1,\operatorname{Tr}A_+)\) 重新归一 \(A_+\)，按 (22) 得 \(H\)。
2. 从 \(10^{-12}I\) 起倍增加到 \(G\)，直至每列余量为正半定。
   逐组取 \(E_j=(D_1)_j^2/G_j\)。此时整个块矩阵恰为正半定。
3. 令 \(\tau\) 至少为 \(2\max H_{ij}\)。每格取 \(W'/\sqrt p\) 的有理下端，
   注意负号时用较小的分母。对凸函数的导数作 84 步二分后取一条切线，
   只用切线在 0 和 1 的较小端点。以 [rotor.py](rotor.py) 的对数区间独立支付
   真实 \(c\) 及所有切点。恢复 \(\min(M,\text{下端})\)。

下表为 \(K\) 的向上六位小数。普通正性只用 (11)，联立还用第 2 节。
每次增加一位报告都会重新计算遗漏信息，不能跨表复用同一个 \(c\)。

| \(b\) | 两位普通正性 | 两位联立 | 三位普通正性 | 三位联立 |
|---:|---:|---:|---:|---:|
|2|1.039869|1.039568|1.038632|1.038474|
|4|1.077427|1.076555|1.073923|1.073474|
|8|1.114566|1.112995|1.108031|1.107237|
|12|1.136390|1.134399|1.127935|1.126939|

八份联立证书均严格改进所列的普通正性证书。
两种可行域的最优值仍需另证。
若想另跑一次搜索，在本目录执行
`python3 -B matrix_search.py --output /tmp/candidate92.json`，
然后用 `python3 -B -c "from matrix_check import verify; print(verify('/tmp/candidate92.json'))"`。
严格复算只需已有的整数参数，不依赖浮点搜索器给出相同候选。
