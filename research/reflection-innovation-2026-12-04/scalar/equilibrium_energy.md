# 真实四维周期 Wilson 律的单位格点能量

设 \(G\) 是固定紧连通矩阵 Lie 群，\(g=\dim G>0\)，\(\rho\) 是固定忠实酉表示，维数 \(D\)。写
\[
 s(U)=1-D^{-1}\operatorname{ReTr}\rho(U),\quad
 S=\sum_p s(U_p),\quad Y_p=\beta s(U_p),\quad
 f_\Lambda(\beta)=|\Lambda|^{-1}\log\int e^{-\beta S}\prod_e dU_e .
\]
每个正向基本面计一次。Lie 代数用表示的归一迹度量，故在单位元附近 \(s(e^X)=|X|^2/2+O_G(|X|^4)\)。令四维周期格每边至少 \(N_{\min}\ge\beta^{1/20}\)。在充分大的 \(\beta\) 上
\[
 \left|\frac{\beta}{|\Lambda|}\mathbb E_{\beta,\Lambda}S
             -\frac{3g}{2}\right|
       \le C_G\beta^{-1/80}\sqrt{\log\beta}.                       \tag{1}
\]
在等边周期格上，六种取向的 \(Y_p\) 均值都趋于 \(g/4\)。这正是四维格点 Maxwell 曲率在三种横向边自由度上的能量预算。估计保留有限周期的真实配分函数，允许任意奇偶边长。使用的假设覆盖固定物理周期下十月构造的对数裸耦合。经典工作给出开盒 \(U(N)\) 弱耦合自由能的渐近常数；这里在两种邻近耦合上使用同一有限盒行列式，以比较单位格点能量和条件曲率。[Chatterjee，定理 2.1](https://arxiv.org/abs/1602.01222) · [格点自由能常数的后续计算](https://arxiv.org/abs/2511.07297) · [十月格点律](https://github.com/yang-mills-group/OpenAI-YM-20261028/blob/3456e5e75cf8d4cd558955a5c7638fba2d68f464/PublicWilson.lean#L17-L29)

## 两种小盒的配分函数

用 \(r\) 个顶点作为小盒的每边长度。\(F\) 盒积分所有内部边、只对盒内的完整面加作用。\(D\) 盒还对每个混合面加 \(2s(U_e)\)，其中 \(e\) 为它唯一的内部边。选相对森林，把每个严格内点沿第一轴连到下边界。对 \(D\) 可将森林边设为 1。对 \(F\) 再加入边界表面的一棵生成树，把全部顶点连到同一根。可在盒表面以一个角点为根取最短路树，根到各边界点相距 \(O(r)\)。Haar 逐边左右不变，树变量在各自模型中有归一体积一。记两种树片的弦数为 \(m_F,m_D\)。直接计数给
\[
  m_F=4(r-1)r^3-r^4+1,\qquad m_D-m_F=|\partial B|-1=O(r^3).
\]
在线性树片内令 \(H_j\) 为一个颜色的二次能量矩阵，作用为 \(a^\top H_j a/2\)。\(H_F\) 来自内部面有向边的差分，\(H_D\) 还包含双倍的边界对角钉扎。两者均满足
\[
          c r^{-8} I\ \le H_j\le C I,\qquad
          |\log\det H_D-\log\det H_F|\le C r^3\log(2r).          \tag{2}
\]
上谱界来自边面次数有界。对自由盒，每根弦与树构成长 \(O(r)\) 的闭路。可在盒内用 \(O(r^2)\) 个面填充：把闭路的每条边与从角点出发、按固定坐标顺序通向这条边两端的两条路径比较，一次至多跨 \(4r\) 个面，相邻路径相消。对 \(D\) 盒用相对树把两端接到边界，再到全为 1 的外层绕回；全格上按坐标换序同样只需 \(O(r^2)\) 个面。这给 \(\max_e |a_e|\le Cr^2\sqrt{a^\top H_j a}\)，乘上弦数开方即得下谱界。在 \(D\) 的弦坐标中删去新增的边界树边，主子块恰是 \(H_F\) 加一个秩 \(O(r^3)\) 的非负对角矩阵。用主子块交错和有限秩交错，至多 \(O(r^3)\) 个首尾谱值影响对数行列式之差，各自对数的绝对值为 \(O(\log(2r))\)。[四维内外面的原始矩阵几何](shell_flux.md)

记 \(t\in[\beta/2,2\beta]\)。当 \(r\) 取与 \(\beta^{1/40}\) 同阶的整数时，两盒的归一 Haar 积分有
\[
 \log Z_j(t)=m_j c_G-\tfrac{g m_j}{2}\log t
                 -\tfrac g2\log\det H_j
                 +O_G(r^{16}\log^3\beta/\sqrt\beta),\quad j=F,D. \tag{3}
\]
这里 \(c_G\) 包含单位元处归一 Haar 密度及单个 \(g\) 维高斯体积。验证余项时在同一树片使用 \(A_e=\sqrt t\log U_e\)。上面的格点填充也给非线性全局界 \(\max_e\mathrm{dist}(1,U_e)\le Cr^2\sqrt{S_j}\)，因为填充时引入的各面只受共轭，且 \(s\ge c_G\mathrm{dist}^2\)。在所有弦的半径 \(t^{-1/2}\) 球上积分给 \(Z_j\ge\exp[-C_G r^4\log\beta]\)。因此当 \(H=C_G r^4\log\beta\) 时，全律在 \(\max|A_e|>H\) 的概率小于任意固定逆幂；在线性高斯中同样由卡方尾给出。在共同小球内，面作用的缩放误差逐面 \(\le C_GH^3/\sqrt\beta\)，Haar 对数 Jacobian 逐边 \(O_G(H^2/\beta)\)。对两律分别剔除小概率尾，再比较未归一化积分对数，即得 (3)。这项计算只比较 \(O(r^4)\) 个变量的真实归一积分，不要求先识别大体积行列式的极限。[四维群积分的局部比较](shell_weak_growth.md)

## 以同一分块夹住两种耦合

每轴以间隔 \(r+1\) 排放边长 \(r\) 的顶点盒，到周期缝前取整数个，余下部分留空。设盒数为 \(K\)。当 \(N_{\min}\ge r^2\) 时，全部非盒内链接、以及完全在这些链接上的面只有 \(O(|\Lambda|/r)\) 个，且 \(Kr^4/|\Lambda|=1+O(1/r)\)。两盒各自的内边无法出现在同一面。删去所有非盒内作用即得 \(Z_\Lambda(t)\le Z_F(t)^K\)。

反向限制全部非盒内链接落入单位元 \(t^{-1/2}\) 球内，总对数 Haar 代价至多 \(C_G|\Lambda|\log\beta/r\)。在这个限制下，完全在盒外的面有 \(t\,s\le C_G\)。每个混合面是一个内边 \(U_e\) 与至多三个小群元的乘积（可取逆与换序）。用
\(s(U)=\|\rho(U)-I\|_{\rm HS}^2/(2D)\) 的三角不等式给 \(t\,s(U_p)\le 2t\,s(U_e)+C_G\)。因此
\[
   K\log Z_D(t)-C_G|\Lambda|\log\beta/r\ \le \log Z_\Lambda(t)
                                    \le K\log Z_F(t).
\]
由 (2)–(3)，存在一个与 \(t\) 无关的 \(c_{\Lambda,r}\)，使
\[
\left| f_\Lambda(t)-c_{\Lambda,r}
       +\frac{gK m_F}{2|\Lambda|}\log t\right|
 \le C_G\left(\frac{\log\beta}{r}
                  +\frac{r^{12}\log^3\beta}{\sqrt\beta}\right)=:\epsilon .
\]
选择同一个 \(r=\lfloor\beta^{1/40}\rfloor\) 用于全部 \(t\)（可就近取奇数），便有 \(\epsilon=O_G(\beta^{-1/40}\log\beta)\)。用凸函数 \(f_\Lambda\) 的左右割线，在 \(t=(1\pm h)\beta\) 估计 \(\beta f'_\Lambda(\beta)=-\beta\mathbb E S/|\Lambda|\)，误差 \(O_G(h+\epsilon/h)\)。取 \(h\) 与 \(\sqrt\epsilon\) 同阶，且 \(K m_F/|\Lambda|=3+O(1/r)\)，证明 (1)。[选边、树片及行列式的确定性复算](equilibrium_energy.py)

总能量的饱和值在下一步限制真实外部的平均通量。每个局部 Gaussian 盒中不可预测的中心能量已从下方逼近 \(g/4\)，剩余的外部条件平均曲率只以模长平方出现。总能量饱和可直接限制这项非负余量。[周期场中局域标量和增长时距的两点函数](equilibrium_curvature.md)
