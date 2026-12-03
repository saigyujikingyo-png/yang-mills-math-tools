# 只给实际正能差的输出计费

这一页在单个局域词上使用[重叠窗原格幂界](../corner-team/seed7-explore.md)与[原亲和度恒等式](../thermal-return/AFFINITY.md)。不再按空间动量数付费。它给高速收敛情形更大的间隙下端，亦允许冷热两圆在非常小的能差内有不同的热权分配。

沿用[两次比较](FACES.md)的 p、w、u 和 \(a_0,a_1\)。在中性迹时 p、w 分别按各自中性配分归一。取一个叶的自伴局域带核 A，按[幂率递推](../real-crossing/AMPLIFY.md)给该叶施加固定充分高阶整组时间差。固定 \(\tau>0\)，用[热行分解](../phase-rank/TREE.md)的全迹量
\[
 \sigma_\tau(i,l)=\sqrt{\pi_i}\,R_{i,ll},\quad
 \sum_l(\sum_iR_{i,ll})^2\le K,\qquad
 \sum_i (\sum_l\sigma_\tau(i,l))^2/\pi_i\le F .
\]
其中 \(\pi_i=e^{-PE_i}/Z_{\rm all}(P)\)，中性入端 \(\pi_i=c p_i,\ c=Z_0(P)/Z_{\rm all}(P)\)。用全迹时 \(c=1\)。任取 \(\alpha<3\) 可使 \(K\le P^{-\alpha+o(1)}, F=O_\tau(1)\)。有缓冲的四词读数给 F。局域 A 保持电通量，以下读数 \(\sigma^c\) 只求和指定选择内的入端，仍用全迹分母。

## 1　平方亏量的幂次可直接加到 3 上

令 \(\phi_i=1-a_0\sqrt{w_i/p_i},\ D_0=1-a_0^2\)。则
\[
 \sum_i p_i\phi_i^2=D_0,\qquad
 \phi_i-e^{-(P-t)\omega/2}\phi_l=1-e^{-(P-t)\omega/2},\quad
 \omega=E_l-E_i .
\]
任意 \(0<\varepsilon<E\)，
\[
 \sigma^c_\tau([\varepsilon,E])
 \le \frac{\sqrt{cD_0}}{1-e^{-(P-t)\varepsilon/2}}
                 \left(\sqrt F+e^{tE/2}\sqrt K\right).                 \tag{20}
\]
第一项按 i 作行 Cauchy。第二项用
\(\sqrt{\pi_i}e^{-(P-t)\omega/2}=\sqrt{cp_l}e^{t\omega/2}\)，先在 l 列求和，再用上面的平方和。每列只用一次，所有非负项都可放开到全迹。

若 \(t\sim C\log P,\ D_0\to0,\ D_0\le P^{-g+o(1)},\ g\ge0\)，则
\[
                               \Delta\ge(3+g)/C                       \tag{21}
\]
对指定提取的每个支撑相成立。即使只证 \(D_0\to0\)，也给出 \(3/C\)，无需另测平移缝。证明在第 3 节。

## 2　不要求冷热亲和度趋一的增益

写 \(L_i=\log(p_i/w_i)\)。在同一基底
\(L_l=L_i-(P-t)\omega\)。若有 \(b\ge0\) 使每个 \(\delta>0\) 都有
\(p\{L_i>(b+\delta)\log P\}=o(1)\)，并且对每个固定 \(h>0\) 有
\[
            T_h=w\{L_l<-(P-t)h\}\le P^{-g+o(1)},\qquad g\ge0,          \tag{22}
\]
则 \(\Delta\ge(3+g-b)_+/C\)。不使用 (22) 的额外衰减时总能取 \(g=0\)。第一条件可由[四长度](SHORTER.md)用 \(b=A B_*\) 证明，或由 (11) 证明，因为 \(p_i/w_i=a_0^{-2}(p_i/u_i)^2\) 且 \(p,u\) 的全变差趋零。前者取任意严格大于 \(A B_*\) 的幂再逼近。

事实上，删去上述坏入端只付 \(\sqrt{cF p_{\rm bad}}\)。其余入端在 \(\omega\in[\varepsilon,E]\) 时，输出必属于 \(T_{\varepsilon/2}\) 的集合。利用
\(\pi_i\le cP^{b+\delta}e^{tE}w_l\) 得
\[
   \sigma^c_\tau([\varepsilon,E])
   \le\sqrt{cF p_{\rm bad}}+
             \sqrt{cP^{b+\delta}e^{tE}K\,T_{\varepsilon/2}} .         \tag{23}
\]
这使冷热两圆间几乎简并的重新分配不进入第二项。两概率的阈值不需要知道真空能量。\(L_l/(P-t)\) 就是两端弦斜率定义的能量原点减去 \(E_l\)。

## 3　极限与零点

固定缓冲 \(\tau\)。正测度 \(\sigma^c_\tau\) 在两侧都有固定小指数矩的统一上端，将时距分别变为 \(\tau/2,3\tau/2\) 后用原分离矩即可。沿共同子列取弱极限，双边 Laplace 变换在零邻域由[单站选择](../phase-rank/DISINTEGRATE.md)和逐槽差分极限给定，即所选相测度下带缓冲的原词谱乘以 \(\omega^{2d}\)，d 为该叶所用差分阶。有限格步的偏差以略宽的指数矩支配。此变换唯一确定弱极限。对任一严格内开的正能带用 (20) 或 (23) 及弱收敛，能带的极限权为零。去掉导数只在严格正带上进行。中性未归一相测度至少为 \(\nu/8\)，稠密等时词及满支撑给共同结论。

对无穷多个未知常数的条件要注意极限次序。每个固定 \(\varepsilon\) 可以有不同的阈值和常数，(22) 的 g 必须共用。特别地若任一支撑相见到 \((0,E)\) 的低谱，则在 \(CE<3\) 时 \(D_0\) 不能有趋零子列，在 \(CE\ge3\) 时 \(\limsup(-\log D_0)/\log P\le CE-3\)。第 265 阶段同长圆的旧空间数据不能充当这里两个不同时长的 \(D_0\)。
