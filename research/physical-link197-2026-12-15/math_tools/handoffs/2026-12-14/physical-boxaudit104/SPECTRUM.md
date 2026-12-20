# 两个对数系数的直接谱证明

本页由 [主文 (D)、(F)](README.md) 出发，只用有限区间的正弦和余弦基。标量响应是非负和，自旋双插入在负对数中取负号。以下 \(R\) 为整数，所有频率均无绕回。

## 1　一维和张量记号

写 \(p_a=\pi a/R\)，\(\lambda_a=4\sin^2(p_a/2)\)。Dirichlet 轴的归一基为
\(\sqrt{2/R}\sin(p_a x)\)，\(a,x=1,\ldots,R-1\)。
Neumann 轴的归一基为
\(\sqrt{(2-1_{a=0})/R}\cos(p_a(x+1/2))\)，\(a,x=0,\ldots,R-1\)。
两者特征值同为 \(\lambda_a\)。令 \(S\) 为轴内前移、缺项补零，\(X\) 为位置乘子。对任一轴，
\[
 q_{ac}=\langle\varphi_a,[\Delta,X]\varphi_c\rangle
       =(\lambda_a-\lambda_c)\langle\varphi_a,X\varphi_c\rangle
       =-\langle\varphi_a,(S-S^*)\varphi_c\rangle .                 \tag{1}
\]
尤其 Neumann 端点也满足此式。令旁观两轴频率为 \(u,v\)，省写
\(G_{ab}=(\lambda_a+\lambda_b+\lambda_u+\lambda_v)^{-1}\)。

## 2　标量项的精确非负和

对 [主文](README.md) 的 \(D_z\) 或 \(L_z^i\) 任一标量块 \(L_z\)，有
\[
 (\log\det L_z)''\big|_0
 =\frac{\kappa}{2R^4}
  \sum_{a,b,c,d,u,v}|q^0_{ac}|^2 |q^1_{bd}|^2
                    G_{ab}G_{cb}G_{ad}G_{cd}.                     \tag{2}
\]
上标 \(0,1\) 标轴，各自的两个频率都取该轴允许的范围。证明时先用 \(b_{\rm field}=z/R^2\) 作参数。轴 1 的联络 Laplace 恰为该轴零场块经 \(e^{b_{\rm field}X_0X_1 J}\) 共轭，其他轴不变。记 \(x_{ac}=\langle\varphi_a^0,X_0\varphi_c^0\rangle\)。对数的双一次插入给
\(-\kappa\sum x_{ac}^2 |q^1_{bd}|^2 G_{ab}G_{cd}\)。
二次单插入只看 \(X_0^2\) 对角元。固定轴 0 的模 \(a\)，若给整条轴 1 加恒相，行列式不变，故该单插入恰为
\(+\kappa\sum x_{ac}^2 |q^1_{bd}|^2 G_{ab}G_{ad}\)。
将差按 \(a,c\) 对称化，核因子变为
\((G_{ab}-G_{cb})(G_{ad}-G_{cd})/2\)。用 (1) 给 (2)。

## 3　轴重叠与边界频率的估计

用 \(K=(a^2+b^2+u^2+v^2)^{1/2}\ge1\) 表示频率半径。取二进壳 \(K\asymp k\) 时，四元组数至多 \(Ck^4\)。写 \(Q_{ac}=R q_{ac}\)。有
\[
 |Q_{ac}|\le C\left(\frac{\min(a,c)}{1+|a-c|}+1\right),\qquad
 \sum_{|c-a|\le K/10}|Q_{ac}|^2
             =4R^2\sin^2 p_a+O(K^{3/2}).                           \tag{3}
\]
给出推导以区分两套边界。让 \(S-S^*\) 作用于第 \(a\) 个基函数。Dirichlet 情形得到 \(2\sin p_a\) 乘同频余弦，沿原有 \(R-1\) 点归一后的平方范数系数为 \(1-2/R\)。Neumann 情形先按半格余弦公式延至两端之外再求差，得到 \(-2\sin p_a\) 乘同频半格正弦。其非零频率的归一系数恰为一，零频的此项为零。实际缺项只在两端产生大小 \(O(R^{-1/2})\) 的修正，投到每个模并乘 \(R\) 后为 \(O(1)\)。

以上纯三角项从 \(a\) 投到 \(c\)，乘 \(R\) 后至多 \(C a/(1+|a-c|)\)。这是将积化和差后求几何级数，和频 \(a+c\) 到 \(0,2R\) 的距离都不小于 \(|a-c|\)。由反对称性可取 \(a,c\) 较小者。纯三角项在 \(|c-a|>K/10\) 上的平方和至多 \(Ca^2/K\le CK\)，局部端点修正平方和至多 \(CK\)，与主项的交叉至多 \(CK^{3/2}\)。这就证明 (3)。还得到
\[
 \sum_{|c-a|\le K/10}|c-a|\,|Q_{ac}|^2
                                  \le C K^2\log(2K).               \tag{4}
\]

## 4　标量首常数

令 \(\Lambda_{ab}=R^2/G_{ab}\asymp K^2\)。在 (2) 中用 \(Q,\Lambda\) 替换 \(q,G\)，外部 \(R^{-4}\) 正好消掉。先处理至少一个频差超过 \(K/10\) 的部分。因 (2) 对 \(a,c\) 及 \(b,d\) 各自对称，可把两对的较小频率都放在前面。重算的 \(K\) 只会更小，远区仍满足同一不等式。令 \(l=c-a\ge0,m=d-b\ge0\)。则
\[
 \Lambda_{cb}\gtrsim K^2+l^2,\qquad
 \Lambda_{ad}\gtrsim K^2+m^2,\qquad \Lambda_{cd}\gtrsim K^2.
\]
由 (3)，
\[
 \sum_{l\ge0}|Q_{a,a+l}|^2\,\frac{K^2}{K^2+l^2}\le CK^2,\qquad
 \sum_{l>K/10}|Q_{a,a+l}|^2\,\frac{K^2}{K^2+l^2}\le CK .
\]
第二轴同理。每壳远区总和至多 \(Ck^4 k^{-8} k^3=C/k\)，可和。

在余下近区保持原来的指标次序。把四个分母统一为 \(\Lambda_{ab}\)，相对误差至多 \(C(|a-c|+|b-d|)/K\)。由 (3)、(4)，每壳付费 \(C\log(2k)/k\)。再用 (3) 替换两个局部平方和，误差每壳 \(O(k^{-1/2})\)。故
\[
 (\log\det L_z)''\big|_0
 =\frac{8\kappa}{R^4}\sum_{a,b,u,v}
       \frac{\sin^2 p_a\,\sin^2 p_b}
            {(\lambda_a+\lambda_b+\lambda_u+\lambda_v)^4}+O(1).    \tag{5}
\]
低频处可替成 \(|p|^{-4}\theta_0^2\theta_1^2\)，\(p=(p_a,p_b,p_u,p_v)\)，\(\theta=p/|p|\)。误差 \(O(|p|^{-2})\) 经 \(R^{-4}\) 加权后有界，远离原点贡献也有界。任一 Neumann 零频超面至多有三维和，二进壳费用 \(C/k\) 可和。正频区域按格距 \(\pi/R\) 与正象限积分比较，首壳有界，其余壳内被积函数的一阶导数 \(O(|p|^{-5})\) 再给 \(C/k\)。因此
\[
 R^{-4}\sum |p|^{-4}\theta_0^2\theta_1^2
     =\frac{1}{8\pi^2}\,\frac1{24}\log R+O(1).
\]
这里正象限面积因子为 \(2\pi^2/(16\pi^4)\)，四维球面上 \(E\theta_0^2\theta_1^2=1/24\)，可由 \(E\theta_0^4=3E\theta_0^2\theta_1^2\) 和 \(\sum_i\theta_i^2=1\) 求得。乘 \(8\kappa\) 恰为 \(\kappa/(24\pi^2)\) 倍 \(\log R\)。[主文 (F)](README.md) 中四个半块扣一整块，净系数相同。

## 5　自旋项

先看 [主文 (D)](README.md) 的两个对角块。它们只含 Dirichlet 轴 \(j\) 上的 \(S_j-S_j^*\)，其作用二范数至多相应差能量平方根的两倍。故
\(\|(S_j-S_j^*)(L_0^i)^{-1/2}\|\le2\)。再用
\(\operatorname{Tr}(L_0^i)^{-1}=O(R^4)\)，两个对角块的双插入合计 \(O(R^4)\)。

对非对角块定义从 Dirichlet 到 Neumann 位置的算子
\[
       (Bf)(x)=f(x)+f(x+1),\quad 0\le x<R,\qquad f(0)=f(R)=0,
 \qquad P_{ac}=\langle N_a,BD_c\rangle .
\]
\(N,D\) 分别为 §1 的两套基。\(BD_c(x)=2\cos(p_c/2)\sqrt{2/R}\sin(p_c(x+1/2))\)。同前求几何级数及平方和，
\[
 |P_{ac}|\le C/(1+|a-c|),\quad
 \sum_a P_{ac}^2=4\cos^2(p_c/2),\quad
 \sum_c P_{ac}^2=4\cos^2(p_a/2)+O(1/R).                            \tag{6}
\]
末式可直接把 \(B^*N_a\) 在 \(1,\dots,R-1\) 上求范数，含 \(a=0\)。

两个非对角块在 \(\operatorname{Tr}G V_0 G V_0\) 中合计
\[
       \frac{\kappa}{2}\sum_{a,b,c,d,u,v}
                       P_{ac}^2P_{db}^2G_{ab}G_{cd}.               \tag{7}
\]
这里 \(a,d\) 为 Neumann，\(b,c,u,v\) 均为 Dirichlet。仍按 §4 分远近。远区用 \(G_{ab}G_{cd}\le(G_{ab}^2+G_{cd}^2)/2\)。若频差最大值超过 \(K/10\)，则也至少是 \((c^2+d^2+u^2+v^2)^{1/2}\) 的一个固定正比例。由 (6) 远尾平方和至多 \(C/K\)，相应的反向估计也成立，故除以 \(R^4\) 后每壳为 \(O(1/k)\)。近区以 \(G_{ab}^2\) 替换乘积，(6) 的截断一阶矩至多 \(C\log(2K)\)，故每壳代价 \(C\log(2k)/k\)。最后补齐 (6) 的平方和，以 \(16\) 替换两权的乘积，每壳另付 \(C(1/k+1/R+k^2/R^2)\)。各项对二进壳可和。所以
\[
  R^{-4}\operatorname{Tr}G V_0 G V_0
     =8\kappa R^{-4}\sum_{a,b,u,v}G_{ab}^2+O(1)
     =\frac{\kappa}{\pi^2}\log R+O(1).
\]
末步用 §4 同一象限积分，角权换为一。再乘负二分之一得 [主文 (A)](README.md) 的 \(\mathcal S_R\)。这一推导没有把大盒对数渐近式当成相邻盒斜率收敛的断言。
