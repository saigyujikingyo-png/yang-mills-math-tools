# 紧支正定模型可严格保留多少阶的原 Wilson 导数

[COMPACT](COMPACT.md) 给了一个保持四轴单步正性、逐面小、
裸位移导数恰为原总面的光滑律。下面再把在单位矩阵的
**精确**吻合阶数提高到正确量级。只用实 Euclid 空间高斯的 Hermite 展开。
上端和构造在有限格的面权上独立成立。
将它们传到全部原十盒的形状极限仍采用 [JET](JET.md) 的纸面前提。

## 1　两侧界

仍记 \(t=M/\sqrt b,\ M=e^{(\log\log b)^2}\)，\(\beta=B^0_{N,p}+s\)，
固定 \(s\) 的任意紧段。存在只依赖原群和固定表示的 \(c>0\)，
在充分大 \(b\) 时存在同一 \(s\) 无关的 \(C^\infty\) 径向因子 \(h_N\)，使
\[
   w_s(g)=e^{-\beta q(g)^2/2} h_N(u_g-u_1),\qquad
   k=\lfloor c M^2\rfloor,\qquad u_g=\rho(g)/\sqrt{\dim\rho}.
\]
有以下性质。

1. \(w_s\) 为非负、取逆不变、正定类函数，\(w_s(1)=1\)，
   支撑在 \(q\le4t\)，内部严格正。因而四轴各一步的转移正半定。
   对真实有限格 \(\partial_s\log Z_T^{w}=-\mathbf E_{w_s} S\)。
2. \(w_s-e^{-\beta q^2/2}\) 在单位元至 \(2k+1\) 阶导数全部为零。
   例如各 \(0\le j\le k\) 有
   \[
       \sum_\pi(\dim\pi)^2\lambda_\pi^j\widehat w_s(\pi)
           =\sum_\pi(\dim\pi)^2\lambda_\pi^j
                               \widehat{e^{-\beta q^2/2}}(\pi) .           \tag{1}
   \]
   这是对单边卷积谱应用 \((-\Delta)^j\) 后的迹，光滑性给绝对收敛。
   [DELETION (7)](DELETION.md) 的整层 Gauss 热律还有其它因子。
3. 所有 \(y\) 上 \(0\le h_N(y)\le1+e^{-c_1 M^2}\)。
   在 \(|y|\le t\)，[COMPACT (3)](COMPACT.md) 成立。
   因而本次可直接用原 \(\beta\) 进入 [JET](JET.md)，不需校准二阶项。
   [COMPACT (4)](COMPACT.md) 的任意固定阶局部 Ward 上端也成立。

反过来，对任意固定 \(A\)，一个归一光滑正定类函数
若支撑在 \(q\le A t\)，就不能与原 Wilson 在单位处精确吻合到
\(2\lceil C_A M^2\rceil\) 阶。这里取逆不变即可，无需面权非负。
即使只要求它与原 Wilson 在任一极小单位开邻域完全相同，
也和该紧支要求矛盾。

## 2　为什么不可能无限阶吻合

取固定非平凡的周期一参数群 \(g(\theta)\)，周期 \(2\pi\)，故
\(q(g(\theta))\asymp|\theta|\) 在原点附近。
在此圆上正定归一且取逆对称的光滑函数为
\(W(\theta)=\mathbf E\cos(L\theta)\)，\(L\) 对称整数值，所有矩存在。
原 Wilson 限制 \(W_\beta\) 的频率律 \(L_0\) 是强度 \(\beta\)、
跳跃为有界对称整数的复合 Poisson。
这由 \(\rho(g(\theta))\) 的整数权和实迹直接展开得到。
因而在小实数 \(v\) 处
\[
            \mathbf E\cosh(v L_0)\le e^{C\beta v^2}.
\]
取 \(\theta_*=C'_A t\) 使 \(q(g(\theta_*))>A t\)，
此时 \(W_\beta(\theta_*)\ge e^{-C\beta\theta_*^2}\)。
若到 \(2j\) 阶的导数吻合，则 \(L,L_0\) 到 \(2j\) 阶的矩相同。
由余弦在 \(2j-1\) 阶的 Taylor 余项，
\[
  |W(\theta_*)-W_\beta(\theta_*)|
     \le 2\frac{\theta_*^{2j}}{(2j)!}\mathbf E L_0^{2j}
     \le 2\,4^{-j} e^{4C\beta\theta_*^2}.
\]
令 \(j=\lceil C_A M^2\rceil\) 足够大，与 \(W(\theta_*)=0\) 矛盾。
只要求连续正定且近单位相同也足够。
此时考虑 \(\mathbf E[((2-2\cos(vL))/v^2)^j]\)。
展开后对充分小 \(v\) 恰等于 \(L_0\) 的相应期望。
先 Fatou 得 \(2j\) 次矩有限，再支配收敛得相等。

## 3　一个有有限阶矩约束、支撑紧的高斯替代

用固定实维数 \(m=2(\dim\rho)^2\)，酉 Fourier 变换以
\(e^{-i x\cdot\xi}\) 为核并归一化。
\[
    \psi_0(x)=\pi^{-m/4}e^{-|x|^2/2},\quad
    H_\alpha(x)=\prod_{i=1}^m
           \frac{{\rm He}_{\alpha_i}(\sqrt2 x_i)}
                             {\sqrt{\alpha_i!}},\quad \psi_\alpha=H_\alpha\psi_0 .
\]
其中 \({\rm He}_l\) 的生成函数是 \(e^{zu-u^2/2}\)。
\(H_\alpha\) 在 \(\psi_0^2 dx\) 正交归一，
\(\widehat\psi_\alpha=(-i)^{|\alpha|}\psi_\alpha\)，均可由生成函数逐项积分核对。
设大参数 \(R\)，\(1\le k\le c_2 R^2\)，\(c_2\) 取充分小。
下证存在实径向 \(\phi\ge0\)，在 \(|x|<2R\) 正，零延拓光滑，使
\[
         \int H_\alpha(\xi)|\widehat\phi(\xi)|^2d\xi
                     =\mathbf1_{\{\alpha=0\}},\qquad |\alpha|\le 2k+1 .    \tag{2}
\]
特别 \(\|\phi\|_2=1\)。

取平滑径向 \(0\le\chi_R\le1\)，在 \(|x|\le R\) 为一，支撑球半径 \(2R\)，
内部正，满足
\[
  \|\partial^\gamma\chi_R\|_\infty
              \le(C k/R)^{|\gamma|}\qquad (|\gamma|\le4k).                 \tag{3}
\]
可取一张固定光滑壁放大到内外半径 \(5R/4,7R/4\)，
再和 \(4k\) 个支撑半径 \(R/(16k)\) 的光滑径向概率密度卷积，
密度均取同一球内正模板的缩放。
每次导数分给一个不同的卷积因子，用该因子的一阶导数 \(L^1\) 界即得 (3)。
对任意固定 \(l\) 和 \(r\ge1\) 还可保证
\[
         |\partial^\gamma\chi_R|^r
                          \le C_{l,r} R^{-lr}\chi_R^{\,r-1}
                                  \qquad (|\gamma|=l).                    \tag{4}
\]
因为原壁用 [WARD 第 2 节](WARD.md) 的平坦零外延，按径向仿射缩放，
其幂次比有此上端。把微分都放原壁上，卷积按带权 Hölder 仍保持 (4)。

取 \(\mathcal I=\{\alpha:|\alpha|\le2k,\ |\alpha|\text{ 为偶数}\}\)，
对实系数向量 \(a\) 设
\(\phi_a=\chi_R(\psi_0+\sum_{\gamma\in\mathcal I}a_\gamma\psi_\gamma)\)。
令 \(F_\alpha(a)\) 为 (2) 的左边减右边，\(\alpha\in\mathcal I\)。
若去掉 \(\chi_R\)，则 \(F(0)=0\)，导数矩阵恰为
\[
                   J_{\alpha\gamma}
                          =2(-1)^{|\alpha|/2}\mathbf1_{\{\alpha=\gamma\}} .
\]
对于实际 \(\chi_R\)，有固定 \(c_3>0\) 使
\[
    \|F(0)\|+\|F'(0)-J\|\le e^{-c_3 R^2},\qquad
                         \|F''\|\le e^{C k}.                              \tag{5}
\]
这里和下文系数空间用 Euclid 范数。下节核对增长常数。
因 \(F\) 是二次多项式，\(a\mapsto a-J^{-1}F(a)\)
在半径 \(2e^{-c_3 R^2}\) 的闭球中映回自身且 Lipschitz 常数小于 \(1/2\)，
只需再减小 \(c_2\)。故有唯一的球内解。
总奇次矩由偶性自动符合。正交群在总次数固定的 Hermite 空间上正交作用，
所有约束等价于同次数内全部多项式的矩约束。
故旋转解仍在球内，由唯一性 \(\phi=\phi_a\) 径向。

## 4　控制 (5) 与正性

对 \(l\le 2k,\ y\in\mathbb R\)，生成函数在 \(|u|=\sqrt{l}\)
上的 Cauchy 估计给
\[
      |{\rm He}_l(\sqrt2 y)|/\sqrt{l!}
                                 \le e^{C l+C |y|\sqrt l}.
\]
零次单独为一。多维相乘，在 \(|x|\le 2R\) 内
\(|H_\alpha(x)|\le e^{C k+C R\sqrt k}\)。
固定阶导数还只多固定次 \(C(1+k)\) 的幂，
对 \(j\le2k\) 阶也只多 \((C\sqrt k)^j\)，由生成函数的导数递推可见。
故取 \(c_2\) 充分小，
\[
      \phi=\psi_0\chi_R(1+d(x)),\qquad
      \sup_{|x|\le2R}|\partial^\gamma d(x)|
                    \le e^{-c_4R^2}(C\sqrt k)^{|\gamma|},\quad
                                     |\gamma|\le2k.                        \tag{6}
\]
这给了所需正性。

为证 (5)，令 \(D_x=-i\nabla\)。各项只需求
\(\langle \chi_R\psi_\gamma,H_\alpha(D_x)\chi_R\psi_\eta\rangle\)
及去掉两处截断的式子，指标都在 \(\mathcal I\)。
前者绝对值至多 \(e^{Ck}\)，差至多 \(e^{-cR^2+Ck}\)，证明如下。

* 对 \(|\eta|\le2k,\ |\delta|\le2k\)，
  \[
     \|e^{|x|^2/8}\partial^\delta\psi_\eta\|_2
                            \le e^{Ck}(C\sqrt k)^{|\delta|}.
  \]
  无导数而 \(|\eta|\le4k\) 时，由上面生成函数上端直接积分可得。
  对导数，用
  \(\partial_i\psi_\eta=\sqrt{\eta_i/2}\,\psi_{\eta-e_i}
               -\sqrt{(\eta_i+1)/2}\,\psi_{\eta+e_i}\) 逐次展开。
  连同 (3) 及 \(k/R\le\sqrt k\)，同界对 \(\chi_R\psi_\eta\) 成立。
  对 \((1-\chi_R)\psi_\eta\) 的无权 \(L^2\) 估计再多 \(e^{-R^2/8}\)。
* \(H_\alpha\) 的单项式系数绝对值以每次 \(C\sqrt k\) 加权后，
  总和 \(\le e^{C' k}\)。
  一维在显式生成函数中把 \(e^{-u^2/2}\) 换为 \(e^{u^2/2}\)，
  然后仍取半径 \(\sqrt l\)，即得 \(e^{C l+C\sqrt{kl}}\)。
  固定维数相乘即证。
  把 \(H_\alpha(D_x)\) 展开后用上一点的估计，再用 Cauchy 即得两项上端。

最后 \(|\mathcal I|\le C(1+k)^m\) 只增加 \(e^{Ck}\)，得 (5)。
各常数 \(C\) 先固定，再选 \(c_2\)，所以 (5)、(6) 可以同时满足。

## 5　放回原矩阵群

取 \(\lambda=B^0_{N,p}-\sqrt b,\ R=\sqrt{2\lambda}\,t\asymp M\)。
用第 3 节的 \(\phi\) 令
\[
 C_\phi(y)=\int\phi(z+\sqrt{2\lambda}\,y/2)
                    \phi(z-\sqrt{2\lambda}\,y/2)\,dz,\qquad
 h_N(y)=e^{\lambda|y|^2/2} C_\phi(y).
\]
原未截断 \(\psi_0\) 的自相关就是 \(e^{-\lambda |y|^2/2}\)。
由 (2) 和 Fourier 反演，直到 \(2k+1\) 阶在 \(y=0\) 完全吻合。
支撑与正性由球的交及 (6) 得出。
因 \(\beta-\lambda\ge0\)，由 [COMPACT 第 1 节](COMPACT.md)
的同一证明知 \(w_s\) 正定。由 (6) 和 \(0\le\chi_R\le1\)
有 \(h_N\le1+e^{-c_1M^2}\)。

配方后 \(h_N\) 是密度 \(\psi_0^2\) 下
\(\chi_R(1+d)\) 在两个平移点的乘积的期望。
当 \(|y|\le t\) 且 \(|z|\le R/2\)，两处截断均为一。
用 (3)、(6) 和其余区域的高斯尾，至
\(l\le{\rm order}_N+6\) 阶，\(h_N-1\) 的一致导数上端为
\[
            e^{-cR^2}(C\sqrt{\lambda k})^l\le e^{-c' M^2}.
\]
末步用 [JET (4)](JET.md)，\(l=O((\log b)^{1/3})+6\)。
这里选 \(k=\lfloor c M^2\rfloor\) 的固定正小常数 \(c\)，使 \(k\le c_2 R^2\)。
这就给出第 1 节和 JET 所需的全部近、远场条件。

最后 (4)、(6) 对每个固定阶 \(l\) 给出
\(\chi_R(1+d)\) 的相同幂次比上端，允许将 \(R^{-l}\) 换成常数。
对两个平移因子用乘法法则，再对其期望用带权 Hölder，
得到 \(h_N |\partial^l\log h_N|^r\le C_{l,r}\lambda^{lr/2}\)
在 \(h_N>0\) 上成立，\(l\ge1\)。
一阶和高阶对数导数的各乘积用提高 \(r\) 后的 Hölder 处理。
用双倍 \(r\) 可再留出 \(h_N^{1/2}\) 的因子保证在外壁平坦消失。
按 [COMPACT 第 3 节](COMPACT.md) 在近场和其余部分分别估计，
得到该文 (4)。棋盘分母只需小球中 \(h_N\ge1/2\)，
也可先把全体 \(h_N\) 同除以 \(1+e^{-c_1 M^2}\)，不影响期望。

这里的精确矩数随裸格细化趋无穷。匹配的最高阶远小于格点数，
没有据此交换裸极限和冷端极限，也未从这些单边矩推出十盒的冷端上端。
