# 第 69 轮　规范体积项的临界尺度展开

本目录只处理原 Wilson 高模试分布中的规范行列式和边 Haar。四条周期在固定正比于 \(m\) 的范围内，\(N\asymp m^4\)，\(m\to\infty\)，\(\tau=\beta^{-1/2}\)，\(m\tau\le c_0\)。图心和小球半径先固定，截断域 \(\mathcal U\) 及高模 \(Z=R\xi,\ Y=Rv\) 见 [LINEAR](LINEAR.md)。速度可取 [ORDER](../spatial-third69/ORDER.md) 的共轭组最大频率分配。所有概率矩均在 \(\xi\) 的完整标准 Gaussian 下计算。

令
\[
 B_J=j_b(\tau Z+\tau^2 Y)-\tau^2J_{b,2}(Z).
\]
本轮在 [GHOST (G12)](GHOST.md) 和 [RATE (G13)](RATE.md) 证明，对每个固定 \(p\ge2\)，
\[
 \boxed{\quad
  \|1_{\mathcal U}(B_J-N\tau^4c_J)\|_{L^p_\gamma}
       +\|1_{\mathcal U}\nabla_\xi B_J\|_{L^p_\gamma}
                      \le C_{a,p}\tau^3\sqrt N\log(2m)=o(1).
 \quad}
\]
梯度没有作用于指示函数。\(c_J\) 是 [DENSITY](DENSITY.md) 给出的普通无限格每点收缩，不依赖固定长宽比、背景、图和最高腿的破并列方式。真实低模末列的相对对数与梯度在同一域下也都是 \(o(1)\)，见 [GHOST §3](GHOST.md)。

1. [LINEAR (G1)–(G5)](LINEAR.md) 利用高模无散度条件，将一阶规范微分的左右 Gaussian 方差都压到 \(O(\log m)\)。这让高于四次的迹在临界尺度消失。
2. [CHAOS (G6)–(G7)](CHAOS.md) 把三次项的二次矩改为 \(O(N\log m)\)，四次项中心化后的二次矩改为 \(O(Nm^2\log^2 m)\)。两项都包含 \(Z,Y\) 的混合收缩。
3. [DENSITY (G8)–(G11)](DENSITY.md) 给出常数 \(c_J\) 的绝对收敛求和式和固定图无关性的证明。第四个循环迹先配对再取绝对值。两份移位网格的奇点采用统一积分上端。
4. [RATE (G13)–(G15)](RATE.md) 控制最高两腿近等长的加权体积，将常数逼近误差定量到 \(O(\log(2m)/m)\)。
5. [来源与离线复算](SOURCES.md) 给出有理级数、\(SU(2)\) 真实体积公式的小格检验、扭转横向投影、混合矩和并列带的计算。

这里没有计算原配分的完整二阶体积系数。还需合并真实作用、试分布的速度 Jacobian、较低阶涨落及其指数可积性，并核对先前每点系数的有限格误差。此文也没有据此宣称固定物理尺度的质量隙。
