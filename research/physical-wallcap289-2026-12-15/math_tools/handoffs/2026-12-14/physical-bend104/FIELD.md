# 四维 Wilson 面的非交换响应

取普通 Wilson 圆，同一群和同一忠实酉表示，度量为归一实迹。四维原格间距暂以一计，每张正面出现一次。\(G\) 为紧矩阵 Lie 群，\(D=\dim G>0\)，\(L_a\) 为四个周期，\(\beta\) 为裸参数，\(\epsilon=\beta^{-1/2}\)。以下固定 \(G\) 连通，四周期为偶数，
\[
        R\to\infty,\quad R\ \text{为整数},\qquad
        \beta\ge R^{16},\qquad
        \min_a L_a/R^{9/8}\longrightarrow\infty .                  \tag{1}
\]
允许逐盒先取时间真空。\(\mathfrak g\) 的实正交基记为 \(E_a\)，
\(\kappa(c,c')=\sum_b\langle[c,E_b],[c',E_b]\rangle\)。
若实李代数单，则为 \(C_A\langle c,c'\rangle\)，与十月
[颜色归一](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/YM/Gauge/Colors.lean#L179-L184)
相同。基本 \(SU(2)\) 为 \(C_A=8\)。

## 1　可观测量及结论

取实的光滑紧支三形式 \(\psi\) 于 \(\mathbb R^4\)。下文用 \(d,d^*\) 表正向格余边界及其计数伴随，各方向按升序一次计。用面权
\[
 w_R=d^*(R^{-1}\psi(\cdot/R)),\qquad d^*w_R=0,\qquad
 R^2 w_R(x)=w(x/R)+O(1/R),\quad w=d_{\rm cont}^*\psi .
\]
因此 \(\sum |w_R|^2\to\int |w|^2\)，\(\|\nabla^j w_R\|_\infty\le C_j R^{-2-j}\)。
可取有限个这样的权，所有支撑在同一固定倍数的 \(R\) 盒内。

在[构造页](FRAME.md)给出只读这个盒的固定倍数内原边的点规变和一组选用的根处随机数。以 \(\xi\ge0\) 表示另加纵向场的方差参数，零值时完全不使用随机数。记变换后原面的矩阵为 \(V_p^\xi\)。其左下角均已送至同一个根标架。记 \(\pi U\) 为李代数上的实正交投影，则 \(\pi U^{-1}=-\pi U\)。先取任意固定 \(c\in\mathfrak g\)，定义
\[
          X_R^\xi(w,c)=\beta\sum_p w_R(p)
                                      \langle c,\pi V_p^\xi\rangle . \tag{2}
\]
所有试量可共用同一份标准纵向噪声。单个向量以根处同时共轭变换，原律包含完整的根处 Haar。取内积、模方或根处共同平均即给规范不变读数。

**主结论。** 对每个固定有限表，同一原场上有
\[
 \boxed{\quad
 E X_R^\xi(w,c) X_R^{\xi'}(v,c')
    =\frac{(1+\sqrt{\xi\xi'})\kappa(c,c')}{16\pi^2}
                      \log R \int_{\mathbb R^4}\!\langle w,v\rangle
                    +O(\sqrt{\log R}) .
       \quad}                                                       \tag{3}
\]
均值在简单群上恰为零。一般情形其范数有界。将表中各项同除以
\(\sqrt{\log R}\) 后得到相应协方差的中心联合高斯极限。特别是 \(\xi=0\) 和
\(X^1-X^0\) 同时给出独立同分布的两张极限表。后者说明纵向标架选择本身能增加同阶的读数。
若不用 \(\pi V\)，而在每张面取四边对数的非交换余项，即
\[
 \log(V_1V_2V_3V_4)-\sum_{i=1}^4\log V_i
                                                                    \tag{4}
\]
并于任一边越出预定小球时将该面的余项取零，(3) 及高斯结论不变。
各边 \(V_i\) 均是变换后的原边，沿面实际定向。
球取得足够小以便四次乘法落在对数图内。对紧交换群，包括 \(U(1)^3\)，(4) 逐场恒为零。非紧实 Maxwell 三色取真实加法群也给零。将三色作人为叉积在该检验中不允许。

## 2　负对数积分的方向和导数

\(S(U)=\sum_p[1-\operatorname{ReTr} U_p/\dim\rho]\)，包括所有电面和磁面。把 (2) 读到的每张面在原积分中换成
\(\exp(-t w_R(p)c)V_p^\xi\)，其余不动。令 \(\mathcal F_R^\xi(t)\) 为这个积分除以原配分后取负对数。辅助随机数也作概率积分。这里给每个原场先构造标架再插入，标架不再依赖 \(t\)。这可看作与原场有关的插入，无需此规变作为整体的变量替换。有限格有
\[
 \begin{split}
 (\mathcal F_R^\xi)''(0)&=\beta E\sum_p w_R(p)^2
       \frac{-\operatorname{ReTr}(c^2 V_p^\xi)}{\dim\rho}
        -\operatorname{Var}X_R^\xi(w,c),\\
 &=\beta\|w_R\|_2^2 |c|^2
       -\frac{(1+\xi)\kappa(c,c)}{16\pi^2}\log R\int |w|^2
       +O(\sqrt{\log R}).                                           \tag{5}
 \end{split}
\]
一阶对数导数为得分 (2)。第二式的第一项必须保留格上范数。因 \(c^2\) 为 Hermitian，接触项偏离单位值的误差由面弦距平方控制，乘 \(\beta\) 后仍为 \(O(1)\)，见[单面矩](../../2026-12-12/variance69/TRANSFER.md)。若关心规范不变插入，可以再对 \(c\) 的共同轨道平均，积分本身不变。静态第一导数的记号随选择的 \(t\) 方向，两次导数不变。

**用途与限制。** 一阶扣减确为正，发生在同一原作用中。仅通过改变额外的辅助纵向场，就可使系数取
\((1+\xi)C_A/(16\pi^2)\) 中任意值。甚至 \(\xi=19/3\) 可使它恰等于十月
\(11C_A/(24\pi^2)\) 的时钟斜率。这里没有把这条数值相等关系解释成有效耦合的重整化。这个插入没给出改变真实热周期所需的两片边缘；(1) 的物理宽度沿对数裸轨道也趋于零。与[裸标架二阶项](../physical-holonomy99/TRANSVERSE.md)的区别在于面权先消掉整个线性旋度，留下的量是实际四边有序乘积的二次项。

证明由[平滑余项](FILTER.md)、[标架](FRAME.md)、[高斯替代](COMPARE.md) 和[角度求和](SYMBOL.md)组成。
