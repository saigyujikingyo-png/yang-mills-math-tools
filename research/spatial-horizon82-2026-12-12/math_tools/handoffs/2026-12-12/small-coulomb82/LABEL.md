# 单轴正标号与特征差

取 \(B_r,C_r,\ r\ge2\)，固定一个坐标轴 \(i\)。记 \(\eta_i\) 为仅该轴乘唯一非单位中心元的正标号，\(\chi^{(i)}\) 为仅检测该轴的中心特征。用 [REST (R7)](../spatial-horizon82/REST.md) 的记号
\[
      Y_n(\eta)=\operatorname{Tr}(U_\eta T^n),\quad
      p_n(\eta)=Y_n(\eta)/\sum_\zeta Y_n(\zeta),\qquad
      r_\eta=-|\mathcal Z|^{-1}\sum_\chi
                               \overline{\chi(\eta)}\delta_\chi ,
\]
其中 \(T\) 已按原首值归一并作 Gauss 投影，\(\mathcal Z=Z(G)^3\)，\(r_\eta\) 只对非单位 \(\eta\) 使用。用 [MIRROR (E37)](MIRROR.md) 的单轴量定义
\[
               T_i^\sharp=\inf\{u>0:2A_i(u/2)=S_i\}.
\]
它可以由 [APPROX (E45)–(E46)](APPROX.md) 给双向误差。则有
\[
 \boxed{\quad
    r_{\eta_i}=\tfrac12\delta_{\chi^{(i)}}(1+O(h^\infty)),\qquad
           T_-(\eta_i)=T_+(\eta_i)=T_i^\sharp .
 \quad}                                                           \tag{E47}
\]
\(T_\pm\) 如 [THRESHOLD (R9)–(R10)](../spatial-horizon82/THRESHOLD.md)。此外，在同一原格窗 \(4\le L_i\le L=h^{-o(1)}\) 和整数 \(n\ge2\) 下，
\[
 \begin{split}
  nh\ge(1+h^\tau)T_i^\sharp,\quad 0<\tau<1/30,\quad n\le h^{-A_0}
       &\quad\Longrightarrow\quad
       p_n(\eta_i)=n r_{\eta_i}(1+O(h^\infty)),\\
  nh\le(1-h^\tau)T_i^\sharp,\quad 0<\tau<2/9
       &\quad\Longrightarrow\quad
       h\log\frac{p_n(\eta_i)}{n r_{\eta_i}}\ge h^{3\tau}/P .
 \end{split}                                                       \tag{E48}
\]
\(A_0\) 是任意固定正数，\(O(h^\infty)\) 表对每个固定 \(D>0\) 均为 \(O_D(h^D)\)。无多项式上限时，第一行可将 \(n r_{\eta_i}\) 改成 [REST](../spatial-horizon82/REST.md) 的有限群跳跃律 \(\nu(n,\eta_i)\)。

## 1　真实平坦路的临界点

单一标号 \(\eta_i\) 的扭转作用恰为 \(2A_i(u/2)\)。这是因为单轴投影从下方给这个数，而 [CRITICAL (D54)](../small-coulomb81/CRITICAL.md) 的轴向常边回提只在该轴扭转。连接中心表的加权距离也恰为 \(S_i\)，投影下端用 [PRICE (D4)](../small-coulomb81/PRICE.md) 的 \(q\downarrow0\)，反向沿直接中心路。故 (E38) 已给 \(T_-(\eta_i)=T_i^\sharp\)。

若有时长 \(u>T_i^\sharp\) 的避中心扭转路，其整条路离中心表有严格正距离。对这条真实平坦路，在 [MIRROR 第 3 节](MIRROR.md) 的删段比较中取任意充分小的 \(R>0\) 使 \(m_R(x)=0\)。两族分别用直接切壁或保占时的重排，得到作用至少为
\(S_i+(R/P)(u-T_i^\sharp)>S_i\)。这一步只用确定性路的比较，与 \(h\) 无关。故 \(T_+(\eta_i)\le T_i^\sharp\)。任意严格亏损路都不能碰中心，得 (E47) 后式。

## 2　去掉额外标号

有精确恒等式
\[
       Z_{\chi^{(i)}}(B_h)/Z_0(B_h)
                       =2\sum_{\zeta:\zeta_i\ne 1} p_n(\zeta).
\]
先取 \(u=nh\) 在 \([(1+h^\tau)T_i^\sharp,P_0']\) 内，\(P_0'\) 为任意固定的空间和对数多项式。对每个 \(\zeta_i\ne1\) 且另有 \(\zeta_j\ne1\) 的多轴标号，应用 [ACTION (A3)–(A9)](../spatial-action81/ACTION.md) 的平坦网表上端。该处 (A4) 取足够大门槛，尾小于 \(e^{-(1+S_i)/h}\)。对每条表的平坦插值路取 \(R=h^{9/100}\)。

* 若整路 \(\mathfrak d\ge R/2\)，由第 1 节同一删段比较，作用至少 \(S_i+h^{9/100+\tau}/P\)。
* 若有时刻 \(\mathfrak d<R/2\)，从该处重切，在整周期上投影到第 \(i,j\) 两个轴。每一轴在 [CRITICAL 第 1 节](../small-coulomb81/CRITICAL.md) 中的动能下端只占用了平行于该轴的边，故可相加。具体对两个平坦表用同一规变比较，逐线 Cauchy，再对两列线求和，取规变下确界及度量速度极限，得
\[
       |\dot x|_Q^2\ge l_i^2|\dot X_i|^2+l_j^2|\dot X_j|^2 .
\]
在第 \(i\) 轴只用其动能和 \(D\ge U_i\)，已经付足 \(S_i\)。第 \(j\) 轴的闭室路从一个中心的 \(O(R)\) 邻域走到另一个中心的 \(O(R)\) 邻域，因整圈边距由 \(\mathfrak d\) 控制。两中心分离，故该轴的额外动能至少为 \(c\,l_j^2/u\ge1/P\)。

两支都压过 (A9) 的 \(O_*(h^{1/8})\) 误差。因此这些多轴项相对于 \(n\delta_{\chi^{(i)}}\) 超幂小。结合 (E36) 后得到
\(p_n(\eta_i)=n\delta_{\chi^{(i)}}(1+O(h^\infty))/2\)。选 \(P_0'\) 足够大以容纳 [REST (R7)](../spatial-horizon82/REST.md) 的多项式定标时刻，同时使该时刻超过 \(2T_i^\sharp/h\)，比较即得 (E47) 前式。再以 (R7) 覆盖更长时刻。这给 (E48) 第一行，在该行任意更长时刻使用跳跃律时，短于 (R7) 的部分可按 [JUMPS (G13)–(G15)](../spatial-joint80/JUMPS.md) 的有限跳率展开将 \(n r_{\eta_i}\) 换为 \(\nu(n,\eta_i)\)。

## 3　临界前的全部整数

由 (E39) 的单轴式和 [UPPER (U17)](../small-bridge82/UPPER.md)，在 \(P_0'^{-1}\le nh\le(1-h^\tau)T_i^\sharp\) 下，指定的 \(Y_n(\eta_i)\) 的负 \(h\) 倍对数不超过 \(S_i-h^{3\tau}/P\)，因 \(3\tau<2/3\)。分母是平凡扇区迹的固定倍数，用二步迹给 \(e^P\) 上端。由 (E47) 和首值分裂两向式，即得 (E48) 第二行。

更短时间取固定集 \(\Gamma\) 中任一角的轴向平坦表，它在指定 \(\eta_i\) 下与自己规等价。由 [PULSES 第 4 节](../spatial-action81/PULSES.md) 的逐边小球论证，只留该固定标号，得
\(-h\log p_n(\eta_i)\le CV nh+O_*(h)\)。将 \(P_0'\) 取大到 \(CV/P_0'<S_i/2\)，即覆盖所余全部整数 \(n\ge2\)。同样也可将 (E36) 第二行延长到 \(n=2\)，取最长被检测轴的指定正标号即可。

因此 (E48) 判定的是**单轴原标号**的两侧起读时间。多个轴同时扭转仍可能有独立的形状竞争，本页只把它们在单轴读数的指定区间内压到足够小。
