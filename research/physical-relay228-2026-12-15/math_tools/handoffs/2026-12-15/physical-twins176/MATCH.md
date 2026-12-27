# 真保和核的去向由同一时刻的两份独立扩散控制

2026-12-17，TD131–145。沿 [TD31–43](CONTACT.md) 与 [TD122–130](SLAB.md)。取
\(m=m_A\le C_0v_0,\ R_c=1+Xc^2\le C_1\)，两常数固定。结论是从真保和核到独立辅助扩散的一侧支配。这里保留完整的有序起号对和末号对。

## 1　结论

对原单份平稳辅助扩散取
\[
 w_{jk}=\langle I_j,P_m I_k\rangle .
\]
令 \(\pi_{jl;kr}\) 为两份从 \(\rho^2\) 出发，在**同一对**中走实际 \(T^m\)，首末硬号依次为 \((j,l),(k,r)\) 的概率。则对任意 \(\epsilon>0\)，有有限常数 \(C_\epsilon\) 使充分晚的层上
\[
 \boxed{\qquad
        \sum_{j,l,k,r}
             [\,\pi_{jl;kr}-C_\epsilon w_{jk}w_{lr}\,]_+
                          \le\epsilon .
 \qquad}\tag{TD131}
\]
左边 \([s]_+=\max(s,0)\)。所以任何可以随层变化的起末四号事件，只要独立扩散的乘积表质量趋零，真实保和核上的质量也必趋零。每个给定误差容许各自的常数。没有得到统一的逐项密度比。

另外，固定**任意**符号表，用 [TD85](LINES.md) 的确定性线从原律出发，\(v\in[0,1]\) 固定或独立随机，令
\(s_{jk}^\sigma=\Pr\{A(X_0)=j,\ A(X_v)=k\}\)。则
\[
       \sum_{j,k}[\,s_{jk}^\sigma-C_\epsilon w_{jk}\,]_+
                          \le\epsilon . \tag{TD132}
\]
常数与符号无关。平均符号后也成立，允许只计被路径事件标记的一部分。TD131 用的是保和更新走出的真实场，TD132 用的是单份连续试验线。

## 2　带外壁权的对数试验

两种证明共用记法。TD131 中把每个有序号对记为 \(a=(j,l)\)，指标总数 \(N=M^2\)，原律为 \(\mu=\rho^2\)，参考算子 \(\mathcal H=H\otimes I+I\otimes H\)。TD132 中 \(a=j,\ N=M,\ \mu=\rho,\ \mathcal H=H\)。令 \(I_a\) 表示对应硬事件，\(\mu(I_a)\asymp 1/N\)。两份用 \(\Psi_{ah}=\psi_{jh}(U)\psi_{lh}(Z)\)，单份用 \(\psi_{jh}\)。TD130 给
\[
 \sum_{a,h}\big(\|\Psi_{ah}\|^2+m\|D\Psi_{ah}\|^2\big)\le C_* .
 \tag{TD133}
\]
先选图和好路，使全部例外概率小于预定 \(\epsilon_0\)。沿好路，若起号是 \(a\)，在每个批端点或流线时刻均有 \(\Psi_{ah}=1\) 对所有 \(h\) 同时成立。末号在预先的有界列表内。TD131 用 TD38–43，TD132 用 TD109–110 加该页的端点论证。以下 \(C_*\) 可依赖这份固定图与精度，不能再依赖后面选的对数截断或预解式时长。

取 \(0<\lambda<1\)，在原空间定义非负函数
\[
       u_a=(1+\lambda m\mathcal H)^{-1} I_a,\qquad
       F_a=\log(u_a+\delta),\quad 0<\delta<1 .
       \tag{TD134}
\]
这是独立扩散的正预解式，\(0\le u_a\le1\)。用 \(\Psi^2/(u_a+\delta)\) 测试其方程，得到
\[
 \begin{split}
 E\frac{I_a\Psi^2}{u_a+\delta}
      +\frac{\lambda m}{2} E\Psi^2 |D F_a|^2
 &\le E\Psi^2+2\lambda m E|D\Psi|^2 .
 \end{split}\tag{TD135}
\]
因 \(D(u+\delta)^{-1}=-(u+\delta)^{-1}D F\)，交叉项
\(2\Psi D\Psi\cdot D F\) 用一半平方支付。固定格的弱方程允许这个测试，指示的椭圆预解至少有连续版本，也可先把指示用正短时平滑再取极限。对 \(\Psi=\Psi_{ah}\) 求和得
\[
 \sum_{a,h} E\frac{I_a\Psi_{ah}^2}{u_a+\delta}\le C_*,
       \qquad m\sum_{a,h}E\Psi_{ah}^2|D F_a|^2\le C_*/\lambda .
 \tag{TD136}
\]
若直接对全格无权使用第二式，会多付 \(N\)。

## 3　为什么能过每一个实际投影

对真实保和核，按 TD129 的分批走。第 \(i\) 批位置为 \(h(i)\)。给每个 \(a\) 用如下正、反鞅差
\[
 \begin{split}
 &\Psi_{a,h(i)}(X_{i-1})
       [ F_a(X_i)-P_i F_a(X_{i-1})],\\
 &\Psi_{a,h(i)}(X_i)
       [ F_a(X_{i-1})-P_i F_a(X_i)] .
 \end{split}\tag{TD137}
\]
\(X_i\) 在本段指双场批端点。**同一批的两个权逐路径相等**，不同批可改用不同权。二者之差恰是加权原增量。各自二阶矩为 \(\|(1-P_i)(\Psi_{a,h(i)}F_a)\|^2\)，由 TD123、130 后的外权式，上端 \(C E\Psi_{a,h(i)}^2|D F_a|^2\)。于是，若 \(Y_0,Y_1\) 暂指起末状态，\(G_a\) 为从 \(a\) 出发且处于好路的事件，
\[
   \sum_a E\,{\bf1}_{G_a}|F_a(Y_1)-F_a(Y_0)|^2
                       \le C_*/\lambda .\tag{TD138}
\]
确实在 \(G_a\) 上所有权均为一，左边可用两列**未经筛选**的鞅和二阶矩控制。求和用每轮有界次数和 TD136。没有把 \(G_a\) 当作停时或插入鞅差的系数。

对单份流线，改用 \(h=0\)。在好路上对 \(\dot X_t=\sqrt m W(X_t)\) 积分，由 \(\int|W|^2\le2\) 得
\[
 |F_a(X_v)-F_a(X_0)|^2
       \le 2m\int_0^1\psi_{a0}^2(X_t)|D F_a(X_t)|^2\,dt .
\]
在原起点上积分并放掉好路限制，以 \(j_t\) 有界和 TD136 得 TD138。可先作光滑逼近，有限格沿流换元使导数的平方积分收敛。

## 4　从随机时长收回指定的 \(m\)

给任意一张有向起末关系 \(\mathcal A\)，与好路的去向列表取交，仍记为 \(\mathcal A\)。记
\[
 r_{ab}(\lambda)=\langle I_b,u_a\rangle
      = \int_0^\infty e^{-t}
         W_{ab}(\lambda m t)\,dt,\qquad
 W_{ab}(v)=\langle I_a,e^{-v\mathcal H}I_b\rangle .
 \tag{TD139}
\]
记 \(\Pr_{\rm obs}\) 为 TD131 或 TD132 的真实起末读数。取 \(R>1\)，先在起点用 TD136 第一式排除 \(u_a+\delta<e^{-R/2}\)，再在 TD138 排除对数位移大于 \(R/2\)。余下末点 \(u_a+\delta\ge e^{-R}\)。按已知末点密度上端，先对所有原路径再按 \(I_b\) 积分，得
\[
 \Pr_{\rm obs}(\mathcal A)
       \le\epsilon_0+C_*\left(e^{-R/2}+\frac1{\lambda R^2}\right)
                  + C e^R\sum_{(a,b)\in\mathcal A} r_{ab}(\lambda).
 \tag{TD140}
\]
这里 \(\delta\) 在每个有限格上先送零，项数有限。末点密度对真实核为一，对单份流为至多 \(e^2\)。若原关系含图外点，第一项已计全部坏路。

关键选择是 \(R=1/(2\lambda)\)。于是对数位移的代价只有 \(4C_*\lambda\)，而 \(t>1/\lambda\) 的尾乘 \(e^R\) 后至多 \(e^{-1/(2\lambda)}\)，因为全表质量为一。给定 \(\epsilon>0\)，先取 \(\epsilon_0<\epsilon/5\)，固定图，再取 \(\lambda>0\) 充分小，最后取 \(0<a_0<1\) 充分小以舍去 \(t<a_0/\lambda\)。由此若 \(\Pr_{\rm obs}(\mathcal A)>\epsilon\)，则有常数 \(\eta_\epsilon>0\) 与某个 \(v\in[a_0 m,m]\) 满足
\[
             \sum_{\mathcal A} W_{ab}(v)\ge\eta_\epsilon .
             \tag{TD141}
\]
以上对所有关系使用同一组常数。不能把随机时长预解式直接换成一个固定时刻的逐项上端。

每行列表有界，故 \(|\mathcal A|\le C_* N\)。每项至多 \(C/N\)，于是 TD141 至少有 \(\kappa N\) 项各不小于 \(\kappa/N\)，其中 \(\kappa>0\) 固定。对任一这样的项，写
\[
 f=e^{-v\mathcal H/2}I_a,\quad g=e^{-v\mathcal H/2}I_b,\quad
 h_*=\min(f,g).
\]
两函数非负，\(\langle f,g\rangle\ge\kappa/N\)。用 \(fg=h_*\max(f,g)\)，及谱演算和最小值的弱梯度公式，
\[
     \|h_*\|^2\ge c\kappa^2/N,\qquad
     \|D h_*\|^2\le\|D f\|^2+\|D g\|^2\le C/(v N).
     \tag{TD142}
\]
半群保持正性，再用 \(h_*\) 的归一谱律和 Jensen，
\[
 \begin{split}
 W_{ab}(m)
 &=\langle f,e^{-(m-v)\mathcal H}g\rangle\\
 &\ge\langle h_*,e^{-(m-v)\mathcal H}h_*\rangle\\
 &\ge\|h_*\|^2 \exp[-(m-v)\|D h_*\|^2/\|h_*\|^2]
             \ge c_\epsilon/N .
 \end{split}\tag{TD143}
\]
故 \(\sum_{\mathcal A}W_{ab}(m)\ge c'_\epsilon>0\)。取 \(C_\epsilon\ge1/c'_\epsilon\)，把 \(\mathcal A\) 的原关系专取为 \(\Pr_{\rm obs}(a,b)> C_\epsilon W_{ab}(m)\) 的全体位置。若质量大于 \(\epsilon\)，其参考质量下端导致观察质量大于一。故正部和至多 \(\epsilon\)。双份参考半群的核是乘积，恰得 TD131。单份得 TD132。

## 5　真去向的两个推论

**同一条边。** 对 TD111 的正量有向边，按 TD132 的符号平均版，仍有线性多条两两不共号的边额外满足 \(w_{jk}\ge c/M\)。在 TD54 的条件下，也可使其中正比例的起号对在同一去向上既有三份重叠又有
\[
              \pi_{jl;kr}\ge c/M^2,\qquad
              w_{jk}\ge c/M,\quad w_{lr}\ge c/M .\tag{TD144}
\]
具体把真实好路按起末四号分开。按 TD131 舍去 \(w_{jk}w_{lr}<c_0/M^2\) 的图内位置，损失至多预定小量，因为位置数 \(O(M^2)\)。同样舍去 \(\pi\) 太小的位置。TD49 的总和不等式对任何保留子事件仍成立，在每行 \(\eta\) 处只计保留去向即可，按 TD54 分开求和。最后两项用 \(w_{jk},w_{lr}\le C/M\)。这不要求 TD111 的改号边与 TD144 的第一侧改号边重合。

**细交区。** 若 \(\mu_j\) 是 [PC76、77](../physical-count175/WALLS.md) 允许的同一份交区报告条件律，则
\[
 \sup_C\sum_{j,l,k,r}\pi_{jl;kr}
    \big(\operatorname{TV}(\mu_j,\mu_k)^2+
             \operatorname{TV}(\mu_l,\mu_r)^2\big)=o(1).
 \tag{TD145}
\]
直接用 TD131、PC77，先固定误差最后送零。对单份流的相同结论由 TD132 得。真实核的两个末号不必给定初号后相互独立。TD131 仅把原扩散的稀有去向转给真实保和核。它没有反向控制，也没有将两个核在任一总作用层上互换。
