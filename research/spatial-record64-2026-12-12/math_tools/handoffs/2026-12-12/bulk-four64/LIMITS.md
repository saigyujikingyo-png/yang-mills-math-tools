# 从全图信息到物理尺度仍缺的条件

## 1　实际可达的体积

沿 [DENSITY (492)](DENSITY.md) 的同一提取，固定物理周期 \(R\)，原格距 \(\varepsilon\)，\(n=n_r=R/(\varepsilon T)\)，\(\beta\asymp\log(1/\varepsilon)\)。末输出的物理格距为 \(\varepsilon T\)，一次统计的局部反向半径至多 \(C\varepsilon K T\)。在 (492) 的整个范围，这两者都趋零。由两侧估计直接有
\[
   \frac{\log I([U_0];[W])}{\log(1/\varepsilon)}\longrightarrow4,
       \qquad
   \frac{\log I(P;[W])}{\log(1/\varepsilon)}\longrightarrow4 .
\]
确实 \(\log T=O(\ell)\)、\(K\to\infty\)、\(K\le C\ell^{1/3}\)。即使将上述**全图**信息除以任意固定的 \(\beta\) 多项式，仍不能在固定物理盒上得到有界量。这里尚没有把某个慢方向、带源方差或固定物理圈的读数单列出来。

## 2　为何不能按相同证明重新起步

[GREEN](GREEN.md) 的第一行原场积分使用纯 Wilson 作用、固定外墙、真实换元和给定中间噪声的乘积结构。若将 \(U_i\) 当作下一个原输入，给定其外墙以后的密度通常含全部被积掉的原变量。[RESTART (500)](RESTART.md) 进一步给出在整个轨道律上的定量分离。即使允许更换相同群、相同表示的 Wilson 耦合，也不能以趋零的总变差或趋零的正向相对熵密度作这种全图替换。

有限格上有一个精确表达可定位还缺的量。对当前层任一边表 \(v\)，令 \(Q\) 为上一步实际加噪前预测表，新噪声参数为 \(\kappa\)。记 \(G_Q(v)=\sum_e s_G(v_e Q_e^{-1})\)。当前层相对乘积 Haar 的正密度为
\[
          \rho(v)=c_\kappa^{\,\#\mathrm{边}}
                                 E_Q e^{-\kappa G_Q(v)}.
\]
对任意单位速或一般速度的乘积测地线 \(v(t)\)，在 \(t=0\) 以给定 \(v\) 后的真实 \(Q\) 后验记期望，有
\[
    -\frac{d^2}{dt^2}\log \rho(v(t))
       =\kappa E_{Q\mid v}G_Q''(v)
                        -\kappa^2\operatorname{Var}_{Q\mid v}G_Q'(v).
\]
紧致性允许本格直接微分积分。给定一组外边时，对剩余边的任意这种曲线仍成立，因为给定变量的归一常数与曲线无关。若在当前层再取 Coulomb 切片，还须加入真实换元曲率并按对数坐标取二阶变分。上式显示仅有单边惩罚项的上端不能提供 [COVARIANCE (392)](../bulk-three63/COVARIANCE.md) 所需的下端。需要控制给定粗场后的预测协方差，或改用对选定慢读数的比较。

## 3　相对熵方向的反例

只保留「最后独立惩罚噪声」与 \(I(P;[W])=o(n^4)\) 两个输入，无法推出
\(D(\mathsf Q_\gamma\Vert\mathsf P)\) 的正密度。取相同的末噪声与同一群，令预测以概率 \(1-\delta_n\) 为恒等表的随机顶点规范，以概率 \(\delta_n=1/n\) 为逐边独立 Haar。第一分支给出的输出轨道律与选用哪一份顶点规范无关。第二分支输出恰为 \(\mathsf Q_0\)。于是
\[
 I(P;[W])\le\log2+C\delta_n n^4\log(2+\kappa)=o(n^4)
\]
在 \(\kappa\asymp\log n\) 下成立。这里先给分支标识，再在第二分支对每条边使用惩罚噪声相对 Haar 的熵上端。混合律 \(\mathsf P\ge\delta_n\mathsf Q_0\)，故
\[
     D(\mathsf Q_0\Vert\mathsf P)\le\log n,\qquad
        -2\log\int\sqrt{d\mathsf P\,d\mathsf Q_0}\le\log n .
\]
该例改变了预测输入的分布，未改变最后噪声。它检验 (502) 所用条件的边界，未对真实 Run 的反向相对熵作否定断言。

## 4　尚需的物理量

[FLAT (481)](FLAT.md) 只消去均值内点方程在平坦常背景的一次局部系数。它没有确定原转移的最低非零谱值。若采用 [第 63 轮的双带归约](../bulk-three63/TWO.md)，目标仍是同一空间周期和相同裸耦合下不同时间圆之间的条件概率比。例如可用 [RESPONSE (465)](../bulk-three63/RESPONSE.md) 所要求的长臂响应上端，再核 [innovations62](../innovations62/README.md) 的方差假设。本页 (500) 的两种分布是在同一时间几何上对照不同生成方式，不能用来替换那一长臂比较。它也不排除对有限个指定的低频平滑观测作无体积损失的有效近似。
