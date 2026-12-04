# 有限周期盒中一个局部空间表能读到多少零动量响应

固定普通各向同性四维 SU(2) 时间真空，偶空间周期均至少四，体积 \(V\)，\(\beta\ge2\)。写 \(D=(I-P^2)^{1/2}\)，\(Uc=D\sum c_{x,o}B_{x,o}\)，\(B_{x,o}\) 为三种空间基本面半迹。[原 Wilson 的单边下端与径向修正上端](../edge-residual/SPLIT.md)给
\[
 m I\le G=U^*U\le M I,\quad m={8\over6(4+6\beta)(3+12\beta)},\quad M=104/\beta^2,\quad \kappa=M/m\le8424. \tag{1}
\]
这是损失范数下的 Gram。令 \(\Pi_\Lambda,\Pi\) 分别为到指定空间表 \(U_\Lambda\)、全表 U 的正交投影。令 K 为任意空间动量集合，\(Q_K,E_K\) 分别在系数、物理空间投影，\(E_K U=U Q_K\)。\(\iota_\Lambda\) 为系数嵌入。
\[
 t=\|\iota_\Lambda^*Q_K\iota_\Lambda\|,\qquad
 \|E_K\Pi_\Lambda\|^2\le\Theta(t)={\kappa t\over 1+(\kappa-1)t}. \tag{2}
\]
证明是对支撑在 \(\Lambda\) 的单位 c 分解 Uc。带内平方至多 \(M\|Q_Kc\|^2\)，带外平方至少 \(m(1-\|Q_Kc\|^2)\)，取比。只给 (1) 时上端锐，取 \(G=MQ_K+m(I-Q_K)\)。长方体支架 \(n_1\times n_2\times n_3\) 及 \(K=\prod K_j\) 时，
\[
 t\le\prod_j\min(1,n_j |K_j|/L_j).
\]
单轴用集中矩阵的迹及收缩性，三轴用张量积。取向是直和。

若 \(y\) 恰为零动量，每取向用同一组 k 个位置，\(\tau=k/V\)，则
\[
 {\tau\over\kappa-(\kappa-1)\tau}\|\Pi y\|^2
 \le\|\Pi_\Lambda y\|^2
 \le{\kappa\tau\over 1+(\kappa-1)\tau}\|\Pi y\|^2 . \tag{3}
\]
上端对 \(\Pi y\) 用 (2)。下端取常系数 b 满足 \(U b=\Pi y\)，用 \(c=1_\Lambda b\) 作试词。其零模为 \(\tau b\)，其余系数平方和为 \(\tau(1-\tau)\|b\|^2\)，配对平方除成本即给左式。两端对谱在零模及其补上分取 \(m,M\) 的例子分别取等。任意 y 还有
\[
 \kappa^{-1}\|\Pi y\|^2
 \le {1\over k}\sum_x\|\Pi_{\Lambda+x} y\|^2\le\kappa\|\Pi y\|^2 . \tag{4}
\]
每个坐标出现 k 次，逐表用 (1) 估计 \((U^*y)_\Lambda^*G_\Lambda^{-1}(U^*y)_\Lambda\)，再比回全表。式 (3) 允许预先知道某个方案的体积损失。式 (4) 给分组汇总的费用。一个小支架占精确零动量整表的比例在扩盒时下降，即使存在正质量也如此。时间得分或新空间词须另证适合其自身的 Gram 常数。

立方盒取零动量无迹实极化 M₀。空间面在静止处只有标量与一个立方双重态，各一份。由置换对称，传播的同一极化在旧表上的投影只有 M₀ 方向。写 \(\nu_j=\langle M_0,(1-P^2)P^j M_0\rangle\)，对 f=PM₀ 有
\[
 {\|(I-\Pi)Df\|^2\over\|Df\|^2}=1-{\nu_1^2\over\nu_0\nu_2}. \tag{5}
\]
这是新见证最多可争取的份额，实际响应另计。
