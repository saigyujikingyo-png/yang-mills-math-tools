# 两处移缝的共同动量表与更紧的物理判据

## 1　核对迹、方向与归一

设 \(B_i\) 从右片到左片，源权平方根已吸收，\(D_0=\sum_i\mathrm{Tr}(B_i^*B_i)=Z_0D\)。把平移 U 的复字符投影记为 \(E_\alpha\)，本页所有角在圆上取模 \(2\pi\)。定义
\[
 \pi_{\alpha\gamma}=\frac{\sum_i\|E_\alpha B_i E_\gamma\|_{HS}^2}{D_0}.
\]
这是同一张概率表。实源给同时换号对称。带缝两处插入和完整平移的普通圆读数为
\[
 \begin{split}
 a_j&=\sum_i\mathrm{Tr}(B_i^* U^j B_i)/D_0=E_\pi\cos(j\alpha),\\
 b_j&=\sum_i\mathrm{Tr}(B_i^* B_i U^j)/D_0=E_\pi\cos(j\gamma),\\
 c_j&=\sum_i\mathrm{Tr}(B_i^* U^j B_i U^{-j})/D_0=E_\pi\cos(j(\alpha-\gamma)).
 \end{split}                                                       \tag{5}
\]
算子右乘 U 在核上是第二变量反向移。只核 b 的实部无法检出反号，须同时核 c。将缝推过有源片段时源一并移动。若原先按缝圆归一，两项在做差后都乘 \(Z_{U^j}/Z_0\) 再除普通圆 D。三角不等式给上游 [SEAM](../face-polynomial/SEAM.md) 的 \((a_1-b_1)^2\le2(1-c_1)\)。远侧热动量充分条件里的 Hölder 指数为 \(N/t\)，平方后 \(2t/N\)，不能把 \(M_4/D\) 省去。这里不需要远侧趋于真空。

## 2　从已经约束的全部相对动量获益

写 \(A_j=a_j-b_j\)，\(p=\alpha-\gamma\)。逐对取正弦差，得到严格有限格上端
\[
 |A_1|\le E_\pi 2|\sin(p/2)|
 =\frac4\pi\left(1-2\sum_{j=1}^\infty\frac{c_j}{4j^2-1}\right).       \tag{6}
\]
截至 n 时余项不超过 \(4/[\pi(2n+1)]\)。后一个 \(\pi\) 为圆周率。原有限标签共同物理提取、固定 \(s>0\) 沿 \(s\sqrt T\) 的位移给每个固定 j 的 \(c_j\to e^{-j^2d/2}\)，其中 \(d=\Delta s^2\)。适用条件见 [LIMIT](../strip-gram/LIMIT.md) 及 [seed10](../corner-team/seed10-explore.md)。先固定角数和布局细化，扩盒，再增大角数，最后增大 n。记 (6) 以该极限代入所得函数为 \(G(d)\)。它从 0 严格递增至 \(4/\pi\)，端值是上确界。取 \(X\sim N(0,d)\) 即有 \(G(d)=E\,2|\sin(X/2)|\le E|X|=\sqrt{2d/\pi}\)。若一无界子列的 \(|A_1|\) 有正下端 \(\eta\)，则
\[
 \boxed{\quad \Delta\ge G^{-1}(\eta)/s^2\ \ge\pi\eta^2/(2s^2).\quad}   \tag{7}
\]
无需对插入的两种边缘各自假定高斯。只知道相对角分布时 (6) 可取等。把 p 对称地取在 \([-\pi,\pi]\)，令两角为 \(-\operatorname{sgn}(p)\pi/2\pm p/2\)，p 为零时两角取零。每对差都达到正最大值。有限字符可在四整除的圆上用偶频逼近。这是抽象联合表的锋利度，不声称该表由指定的 Wilson 源达到。

## 3　两种位移给一条现成线性行

对任意实三角多项式 \(f(x)=\sum h_j\cos(jx)\)，若 \(\|f'\|_\infty\le L\)，则
\[
 |\sum h_j A_j|\le L\,E_\pi \operatorname{dist}(p,0).
\]
圆距离的 Fourier 级数为 \(\pi/2-(4/\pi)\sum_{j\ge1,\ j\ {\rm odd}}\cos(jp)/j^2\)，同样绝对收敛。极限不超过 \(\sqrt{2d/\pi}\)。特别取 \(f=\cos x+\cos(3x)/18\)，有 \(-f'=(3/2)u-(2/3)u^3,\ u=\sin x\)，
\[
 3/4-(f')^2=(4u^2-3)^2(3-u^2)/36.
\]
故
\[
 \boxed{\quad \Delta\ge\frac{2\pi}{3s^2}
             \left(\limsup |A_1+A_3/18|\right)^2 .\quad}             \tag{8}
\]
三倍移位取同一整数 U 的三次幂。两个独立位置均须对应自身的缝权。不能把两个上极限先相加。实际冻结行用同一号的 \(D_0(A_1+A_3/18-\eta)\) 或其反向版本，先计交叉成本。若 \(A_3\) 与 \(A_1\) 异号，不保证有增益。等价最优的 Lipschitz 多位置比较可由两边缘在圆上的一阶运输距离给出，上述证书只用两种位移。

## 4　保留负对照

若 B 自伴，则两处迹按循环性完全相等，纵使 \(c_1\) 远小于一。原普通过半弧中点的一张实乘法源给 \(B=S^a F S^a\)，是这种几何。两插入之差不能单独判断该源的质量。更一般地 [BLIND](BLIND.md) 在有限 Wilson 圆使全部缝差、单片矩阵试验同时为零而完整双列可见。非零下端沿物理族仍缺。

[seams.py](seams.py) 从实核矩阵、逐元平移和两重离散 Fourier 分别计算 (5)，并特意换错第二侧方向。又以非恒定正转移核区分普通和带缝分母。表内高斯值用单独尾界核验，数值仅校准常数。
