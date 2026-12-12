# \(A\) 型的加强　真实零模迫使几乎重合的正距离时段很短

本页与 [ATOM](ATOM.md) 给 [CYCLES](CYCLES.md) 的替代证明，不需改动原块路的角或速度。采用 [TYPEA](TYPEA.md) 的 \(n,p,N,D,\widehat B_i\)。记 \(m\le M\le L\) 为三个周期重新排序，\(V=mML\)，置
\[
         J_L=M/m+\log(L/m),\qquad r_*=\frac{c_0}{LJ_L}.            \tag{1624}
\]
\(c_0>0\) 取得充分小，只依群和度量。特别地 \(r_*\le c_0 m^2/V\)，又 \(r_*\ge c V/L^4\)，后一条用 \(M^2+mM\log(L/m)\le C L^2\)。不把 \(L_i\) 当作同阶变量。

## 1　碰撞平面和物理角

记 \(\mathsf L=\operatorname{diag}(L_1,L_2,L_3)\)，
\(\widetilde D=\{a\in\mathbb R^3:a\bmod 2\pi\in D\}\)。沿 (1555) 的一条真实分支最优路，取实角并置 \(y_j=\mathsf L^{-1}\alpha_j\)。三个实和 \(\sum_j y_j\) 固定。动能为 \(\kappa p V\sum_j|\dot y_j|^2/2\)，其中 \(\kappa>0\) 同 (1555)。每个和零的块标量变化均在 (1553) 的李代数内，因为它同时与固定三圈及其所选极大环面交换。反之该环面按块取标量。因此可直接在此仿射平面上变分。

把 [POTENTIAL §2](../small-shape81/POTENTIAL.md) 的单色频率和记为
\[
       S(w)=\sum_{q_i=2\pi b_i/L_i}
                      [\Omega(q+w)-\Omega(q)],
\]
和式每轴取一周期。这里和下面 \(\Omega\) 如 (1548)。按 (1555) 的全部复矩阵块，包括对角块，有
\[
        D(y)=\mathcal D(B)=
          \sum_{a,b=1}^N\sum_{d\in D}
             S(y_a-y_b+\mathsf L^{-1}d).
                                                                    \tag{1625}
\]
确实从块 \(b\) 到块 \(a\) 的复线性映射空间上，作用为标量相位差乘 \(\operatorname{Ad}W_i\)。三个 \(\operatorname{Ad}W_i\) 在全 \(p\times p\) 矩阵空间上有各 \(d\in D\) 一份，因为 (1554) 的 \(p^2\) 个词代表给出相异的共同特征向量。删去单位总标量的贡献是 \(S(0)=0\)。式中每个 \(d\) 的实代表任取。

在 \(j\ne k\)、\(d\in\widetilde D\) 下设
\[
      v=y_j-y_k-\mathsf L^{-1}d,\qquad r=|v|.
\]
反射 \(R_{jk,d}\) 令 \(y_j\mapsto y_j-v,\ y_k\mapsto y_k+v\)，其它不变。它保持三份和及 (1625)，后者因 \(D\) 为群、\(S\) 的周期为 \(2\pi\mathsf L^{-1}\mathbb Z^3\)。反射固定面 \(v=0\) 至少有一项是 \(S(v)\)。这一步保留了零动量的尖点。

时间按 (1556) 的同一 \(\pi_0,z,d^0\) 及一份实移位作扭周期延长。此处可以选 (1553) 的正规化元诱导的置换。也可以直接对任一符合 (1556) 的置换作延长，因该实仿射变换保势与动能，并对所有和零方向给出允许的端点变分。按 [MINIMUM (1511)–(1512)](../small-shape81/MINIMUM.md)，延长路 \(C^{1,1}\)，每个长度 \(T\) 的窗口仍为最优路。

## 2　从尖点得到定号的径向加速度

以 \(\nabla^\circ D\) 表示 (1625) 中删掉当点恰为零频的项后，对所有 \(y_j\) 的普通欧氏梯度。它是对称差商，满足 \(\sum_j\nabla^\circ_j D=0\)。由 [MINIMUM (1515)](../small-shape81/MINIMUM.md)，
\[
                 \kappa p V \ddot y_j=\nabla^\circ_j D
                           \qquad\text{几乎处处}.                   \tag{1626}
\]
可直接按含零模的真实极小路使用 (1515)，这里没有对每份特征相位假设非零。也可如下单独验算。势的右方向导数为 \(\nabla^\circ D\) 的线性项加各零频的 \(|\delta y_a-\delta y_b|\)。若 \(y_a-y_b\in\mathsf L^{-1}\widetilde D\)，则相应反射固定 \(y\)，故 \(\nabla^\circ_a D=\nabla^\circ_b D\)。在这份等值时间集上，\(\ddot y_a=\ddot y_b\) 几乎处处成立，先对 \(C^{1,1}\) 路再对其速度用等值集上导数几乎处处为零即可。零频关系只有可数份。用内支撑变分和可数稠密方向，可得几乎处处对所有和零方向 \(\delta y\)
\[
   \langle \kappa p V\ddot y-\nabla^\circ D,\delta y\rangle
                 \le\sum_{\text{当点各零频}}|\delta y_a-\delta y_b|.
\]
取 \(\delta y=\kappa p V\ddot y-\nabla^\circ D\)，右端为零，即得 (1626)。

当 \(r>0\) 时，令 \(e=v/r\)，固定中点 \((y_j+y_k)/2\) 及其它块，以 \(v=s e\) 定义势的一元限制 \(f(s)\)。由反射有 \(f(s)=f(-s)\)。又 \(f'(0+)\ge1\)，因为对称差商对应的线性项为零，至少 \(S(v)\) 中的 \(q=0\) 给单位右斜率，其它尖点都非负。由 [POTENTIAL (1506)](../small-shape81/POTENTIAL.md)，
\(f(s)+C V s^2/(2m^2)\) 为凸。于是在 \(0<r<r_*\)，
\[
 \tfrac12\langle\nabla^\circ_j D-\nabla^\circ_k D,e\rangle
         =\tfrac12\big(f'(r+)+f'(r-)\big)
                        \ge 1-C V r/m^2\ge\tfrac12 .
\]
故在该开集上几乎处处
\[
         r''=\langle e,v''\rangle+
                  (|\dot v|^2-\langle e,\dot v\rangle^2)/r
                   \ge c/V .                                     \tag{1627}
\]
这是沿真实最优路的正号，不要求其它颜色远离碰撞。

## 3　同一区间内的向量加速度上端

单有 (1627) 不能控制短而快的穿越。这里还需要
\[
       |\nabla^\circ S(w+h)-\nabla^\circ S(w)|\le C_G
                    \qquad(|h|\le 2r_*,\ w\in\mathbb R^3).         \tag{1628}
\]
常数与长宽比无关。按 (1507)–(1508) 的高低分解，高部付 \(CVr_*/m^2\le C\)。低部在 \(|q+w|\le 3/m\) 才需考虑，取周期最近代表。每项梯度有界，非零点的 Hessian 范数至多 \(C/|q+w|\)，包括截断环带。故差值总和至多
\[
   C\sum_{|q+w|\le 3/m}\min\{1,r_*/|q+w|\},
\]
零分母按一取。在 \(|q+w|\le1/L\) 内只有 \(O(1)\) 个点。对二进壳
\(u\le|q+w|<2u,\ 1/L\le u\le 3/m\)，
点数至多 \(C(1+mu)(1+Mu)(1+Lu)\le C Lu(1+Mu)\)。故总和至多
\(C+Cr_*L(1+\log(L/m)+M/m)\le C'\)，得到 (1628)。

反射 \(R_{jk,d}\) 的线性部分交换 \(j,k\)，且对称差商协变。按 (1625)、(1628) 对比 \(y\) 和 \(R_{jk,d}y\)，每个 \(S\) 的参数至多变 \(2r_*\)。故在 \(r<r_*\) 时
\[
         |\nabla^\circ_j D-\nabla^\circ_k D|\le C_G,\qquad
                     |v''|\le C_G/V\quad\text{几乎处处}.          \tag{1629}
\]
若直接用全表 (1511) 的一般上端，这里的长宽比会损失一项。

## 4　所有块对共同适用的时间集

置
\[
 r_{jk}(t)=\operatorname{dist}
       (y_j(t)-y_k(t),\mathsf L^{-1}\widetilde D).
\]
因为 \(\widetilde D\) 的最短非零向量有固定正下端，在 \(r_{jk}<r_*\) 的每一个连通开区间 \(I\) 内，最近 \(d\) 唯一且固定，故 \(r_{jk}=|v|\)。由扭周期延长，\(r_{jk}(t+T)=r_{\pi_0(j),\pi_0(k)}(t)\)，各对都以 \(qT\) 为周期，\(q\) 可取 \(\pi_0\) 的阶。下文对 \(0<\epsilon<1/4\) 证明
\[
 |\{t\in I:0<r_{jk}(t)<\epsilon r_*\}|
                                      \le C_G\sqrt\epsilon\, |I| . \tag{1630}
\]
若 \(I=\mathbb R\)，相应结论为 \(r_{jk}\equiv0\)。

先看有限区间。\(r\) 在 \(I\) 中非负，每个正值开区间按 (1627) 严格凸。因此任两个零点间都为零。若有零点，则正值段至多两份，在零集左侧递减、右侧递增。若无零点，则 \(r\) 在整个 \(I\) 凸。各份 \(0<r<\epsilon r_*\) 的区间长度都至多 \(C\sqrt{\epsilon V r_*}\)，因为对其内部任一闭区间用 (1627) 的强凸中点不等式和 \(r\ge0\) 即得。所以当 \(|I|\ge c_1\sqrt{V r_*}\) 时已有 (1630)。若 \(I=\mathbb R\)，有界性和同一凸性论证排除正值段。

剩下 \(\ell=|I|<c_1\sqrt{V r_*}\)。若有 \(t_0\in I\) 满足 \(r(t_0)<\epsilon r_*\)，则从 \(t_0\) 到右端点的向量位移长度至少 \(3r_*/4\)，因为端点处 \(r=r_*\)。沿该位移方向的速度投影在这段上平均至少 \(3r_*/(4\ell)\)。由 (1629)，其在整个 \(I\) 内的最大变化至多 \(C\ell/V\le r_*/(4\ell)\)，定 \(c_1\) 足够小即可。故该投影在整个 \(I\) 上至少 \(r_*/(2\ell)\)。要通过投影长度至多 \(2\epsilon r_*\) 的区间，时间至多 \(4\epsilon\ell\)，再得 (1630)。反向穿越同样适用，因为投影方向由实际位移决定。

按周期将 (1630) 对全部 \(I\) 相加，必要时从一处 \(r_{jk}\ge r_*\) 开始取完整周期。再对所有 \(j<k\) 求并。取 \(\epsilon=\epsilon_G>0\) 足够小，得到
\[
 \boxed{\quad
    \left|\{t\in[0,T]:\text{每对 }j<k\text{ 都有 }
            r_{jk}(t)=0\text{ 或 }r_{jk}(t)\ge \epsilon_G r_*\}\right|
                       \ge T/2 .
 \quad}                                                            \tag{1631}
\]
最后一步用了并集本身以 \(T\) 为周期，尽管单个块对可能只在 \(qT\) 后回到自身。若 \(N=1\)，(1631) 无需碰撞估计即可成立。下一页 [ATOM](ATOM.md) 只需在这份时间集上保留一份固定的精确重合分组。
