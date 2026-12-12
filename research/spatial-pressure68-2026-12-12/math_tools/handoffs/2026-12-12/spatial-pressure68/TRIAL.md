# 以试分布相对于真实高模律的熵控制配分

取 [REMAINDER](REMAINDER.md) 的记号和
\(\Omega=\{x:\tau\|Rx\|_4<\delta_a\}\)。**在任何一张固定图上**，只要 \(m\) 为二幂，
\(\beta^{1/4}\le m\le c_0\sqrt\beta\)，四条偶周期在 \([m,2m]\) 内，\(c_0,d_a,\delta_a\) 依次按下文缩小到充分小的固定值，便有
\[
 \boxed{\qquad
  \log\mathcal Z:=\log\int_\Omega e^{F(x)}\,d\gamma(x)
       =\tau^2 E_\gamma(U+P^2/2)+O_a(N\tau^4).
 \qquad}                                                           \tag{10}
\]
\(F\) 是原高模相对标准高斯的对数权，取 [STEIN (31)](../variance62/STEIN.md) 的定义。局部图内用简化末列，低模的有限维体积因子另外处理。式 (10) 去掉了 [SHARP (66)](../spatial-maxwell66/SHARP.md) 中的 \(\log(2m)\)。

## 1　凸域和熵的方向

先固定图和 \(d_a,\delta_a\)，使高模精度、体积和 Taylor 上端成立。由 [STEIN (32)–(33)](../variance62/STEIN.md)，当 \(m\tau\) 足够小时，
\[
  d\mu=\mathcal Z^{-1}1_\Omega e^F d\gamma,\qquad
               \nabla^2(|x|^2/2-F(x))\succeq I/2\quad(x\in\Omega).
\]
这里只用 Hessian 上端的证明，它用的是 \(\delta_a,\delta_a^2,m^2/\beta\) 小，无别的增长限制。

给任何在域内紧支撑、平方根密度 Lipschitz 的试概率 \(\nu\)，有
\[
 0\le D_{\rm KL}(\nu\Vert\mu)
      \le\int |\nabla\log(d\nu/d\mu)|^2 d\nu.                       \tag{11}
\]
右端只在正密度处取，等价于 \(4\int |\nabla\sqrt{d\nu/d\mu}|^2d\mu\)。这是曲率下端 \(1/2\) 的对数 Sobolev 估计。为确切给出边界处理，先把闭域上势减 \(|x|^2/4\) 以支撑平面上确界作凸延拓，加 \(D\,\mathrm{dist}(x,\bar\Omega)^2\)，卷积光滑紧支撑概率核，再补回 \(|x|^2/4\)。在每个固定维度，这给出全空间光滑势 \(V\)，有 \(I/2\preceq\nabla^2 V\preceq C_D I\)，上端可依赖平滑半径和维数。

对 \(L=\Delta-\nabla V\cdot\nabla\) 的扩散半群 \(P_s\)，同噪声流的导数沿每条路径满足 \(\dot J=-\nabla^2 V J\)，故 \(\|J\|\le e^{-s/2}\)。对光滑正有界 \(f\) 先取有正下端及有界导数，由 Cauchy
\[
 \frac{|\nabla P_s f|^2}{P_s f}\le
             e^{-s}P_s(|\nabla f|^2/f).
\]
不变密度为归一的 \(e^{-V}\)。同步耦合一份平衡初态，指数收缩保证 \(P_s f\) 趋于常数。熵沿流的导数由分部积分等于 Fisher 信息的负值，故积分 \(s\in[0,\infty)\) 给 (11) 的常数 1。全空间积分分部可先在大球截断，高斯尾及 Lipschitz 漂移使边界项消失。将函数取为固定光滑紧支撑函数的平方加正数，先送正数到零，再送平滑半径到零和 \(D\to\infty\)，由共同仿射下界加 \(|x|^2/4\) 支配收敛。对平方根作局部 Sobolev 逼近即得 (11)。

## 2　速度变换的实际支撑

取 \(T(\xi)=\xi+\tau v(\xi)\)。在开凸集
\(\mathcal A=\{\tau\|A\|_{\rm op}<1/2\},\ A=Dv(\xi)\)
上它是单射，最小伸缩至少 \(1/2\)。这里 \(A\) 对 \(\xi\) 线性，任两点的直段均在该域内。因行列式为正，\(T\) 到像上的逆光滑，导数范数至多 2。

取 Lipschitz 函数 \(0\le\psi\le1\)，在
\[
  \tau\|A\|_{\rm op}\le 1/8,\qquad
  \tau\|Z\|_4\le\delta_a/8,\qquad
  \tau^2\|Y\|_4\le\delta_a/8
\]
同时成立时为 1，三者各在超过对应阈值两倍时取零。可取三个线性过渡截断之积。支撑紧含于 \(\mathcal A\)，像紧含于 \(\Omega\)。因为 \(R\) 单射，\(\|Z\|_4\) 的约束在每一有限维度确实给出有界支撑。由 (4) 和 \(R:\ell^2\to\ell^4\) 的共同上端，前两项 Lipschitz 常数至多 \(C\tau\)。在 \(\mathcal A\) 内第三项的 Lipschitz 常数至多 \(C\tau^2\|A\|_{\rm op}\le C\tau\)。故延零后 \(|\nabla\psi|\le C\tau\)。

取 \(c_0\) 足够小，由 \(E\|A\|_{\rm op}\le Cm,\ E\|Z\|_4+E\|Y\|_4\le Cm\)，三个量的期望均小于对应阈值的 \(1/16\)。前两项用 Gaussian 集中。第三项从 \(\mathcal A\) 作同常数 Lipschitz 延拓，例如用原值加 Lipschitz 常数乘距离的下确界；在原域内用期望上端和 Markov，且原域外概率很小，故延拓的中位数不超过阈值的一半。这里 Gaussian 集中也直接从 (11) 的全空间证明取势为 \(|\xi|^2/2\)，代入 \(e^{s f}\) 后对 \((\log E e^{s f})/s\) 求导，再用 Chernoff 得到。无界 Lipschitz 函数先作光滑截断后取极限。特别
\[
  \gamma\{\psi\ne1\}+E_\gamma|\nabla\psi|^2
                         \le C e^{-c/\tau^2}.                      \tag{12}
\]
\(c_0\) 在所有固定图上统一取小。

## 3　上端和下端只用同一个试分布

置 \(w=\psi^2,\ d\widehat\gamma=w\,d\gamma/Ew\)，\(\nu=T_\#\widehat\gamma\)。在 \(w>0\) 处精确有
\[
   \log\frac{d\nu}{d\mu}(T\xi)
     =\log \mathcal Z+\log(w/Ew)-\mathcal F(\xi).                  \tag{13}
\]
这里 \(\mathcal F\) 中的 \(-\tau P\) 正是 \(-\tau\xi\cdot v\)。行列式来自该变量变换的实际导数。由支撑的内含性，密度平方根可在像外延零，是 (11) 可用的测试。由逆导数上端、(5)、(8)、(12)，
\[
 D_{\rm KL}(\nu\Vert\mu)
 \le 8 E_{\widehat\gamma}|\nabla\mathcal F|^2
                  +32 E_\gamma|\nabla\psi|^2/Ew\le CN\tau^4 .
\]
又 \(0\le E_{\widehat\gamma}\log(w/Ew)\le-\log Ew\)，且
\(
 E_{\widehat\gamma}\mathcal F
     =\tau^2 E_\gamma Q+O(N\tau^4)
\)
由 (8) 和 (12) 成立。对 (13) 积分即得 (10)。该证明的误差只在可显式计算的试分布下求二次矩，强凸性始终用在原高模律上。
