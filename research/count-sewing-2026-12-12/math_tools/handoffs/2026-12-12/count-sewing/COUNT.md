# 同一臂多处删除与有界计数

接[真实删片的推导](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/6576f23080367b3cecdab90da945de5d6f28359a/research/arc-pressure62-2026-12-12/math_tools/handoffs/2026-12-12/arc-pressure62/LAYER.md)。取同一空间、同一裸参数的普通 Wilson 圆。群取紧群，完整 Gauss 投影，所有 Haar 积分归一。记 \(K_s\) 为原时间 \(s\) 的转移核，\(Z(s)=\operatorname{Tr} K_s,\ F(s)=\log Z(s)\)。格步为 \(a\)，所有实际操作的长度对齐原格。各式保留原作用权，任何每步共同正规化只能另行吸收入配重。

## 1　删去任意固定子集

从 \(R=2na\) 出发，在每条臂放 \(m\) 个两步块，\(1\le2m\le n\)。同臂块不可共时间步，可以共端片。删第 \(i\) 个块的中片用
\[
 O_i=\exp\{\beta(E_{AB}+E_{BC}+M_B-E_{AC}^{(2)})\}.
\]
这里 \(E\) 包含该层所有空间边相应的电面，\(M_B\) 为中片全部磁面，长方形用原来两根时间键的真实有序乘积。价格取 \(1-\Re\operatorname{Tr}/\dim\)，各向异性时逐项用其原系数。乘任意子集的 \(\prod O_i\) 后，删去的每张中片不再参与作用。逐个积分它的空间边，两个顶点时间键化成一个乘积与一个自由 Haar。共享端片上的两份半磁权照旧合并。故给定两端时，子集大小 \(k\) 决定删后的臂核 \(K_{(n-k)a}\)。

取 \(a_k\ge0,\sum_{k=0}^m a_k=1\)，给定 \(k\) 后以预定概率 \(d_{k,S}\) 选子集，并独立对另一臂作镜像选择。\(a_k\) 是概率，与格距 \(a\) 区分。给一臂原场加权
\[
  W_\lambda=\sum_{k=0}^m a_k e^{k\lambda}
               \sum_{|S|=k}d_{k,S}\prod_{i\in S}O_i ,
   \qquad u=\frac{1}{m}\partial_\lambda\log W_\lambda .
\]
完整样本律 \(Q_\lambda\) 以 \(W_\lambda \Theta W_\lambda\) 乘原场后归一。\(u\in[0,1]\) 是给定场后该臂删除比例的条件均值。两个计数 \(K,K'\) 在给定场后独立，给定两张共同端片时也独立。积分场后的计数表为
\[
 \pi_{kl}\ \propto\ a_k a_l e^{(k+l)\lambda} Z(R-(k+l)a).
                                                                    \tag{1}
\]
同一能量 \(E\) 条件下它们也独立。准确地说，用原转移正谱含重数，取
\[
 y=e^{\lambda+aE},\qquad P(y)=\sum_{k=0}^m a_k y^k,\qquad
 d\widehat\nu\ \propto\ e^{-R E}P(y)^2\,d\#(E),\qquad
 p_k(y)=a_k y^k/P(y).
\]
在此混合中 \(K,K'\) 同律于 \(p\)。不要求给定场和能量的联合空间。零转移本征值在所有剩余时长为正的项都没有贡献。令 \(g=\sum k p_k/m\)，\(v=\operatorname{Cov}_{Q_\lambda}(u,\Theta u)\)，即
\[
       v=\operatorname{Var}_{\widehat\nu} g
        =\operatorname{Var}_{Q_\lambda} E[u\mid\text{两端}].          \tag{2}
\]
这使分支校正可以直接接入 [UPPER (44)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/96657f01d69b27e65110445c3e5c5822c7a2d363/research/strip-continuation-2026-12-12/math_tools/handoffs/2026-12-12/strip-continuation/UPPER.md)。核必须保持新混合条件律。

## 2　一次混合的两种上端

取 \(a_0,a_m>0\)，记 \(\tau=R-ma,\ h=ma\) 及
\[
     J=F(R)+F(R-2ma)-2F(R-ma).
\]
仅取计数表的四角就有 \(e^J=\pi_{00}\pi_{mm}/\pi_{0m}^2\)。对两独立能量 \(y,z\) 取 \(y<z\) 时，
\[
  g(z)-g(y)=\sum_{i<j}\frac{j-i}{m}
       [p_i(y)p_j(z)-p_j(y)p_i(z)]
     \ge p_0(y)p_m(z)-p_m(y)p_0(z)\ge0.
\]
交换两点后同时反号。将差平方平均再除二，右端正是二阶 Gram 行列式，故
\[
             e^J-1\le v/\pi_{0m}^2.                                 \tag{3}
\]
无需预知最佳配重。分母下端必须按同一批次支付。

若另有对称先验 \(a_k=a_{m-k}\)，\(c=a_0=a_m>0\)，记偏离 \(b=E_{Q_\lambda}u-1/2\)。只要 \(v+b^2<c^2\)，还有
\[
 \boxed{\quad J\le 4\,\operatorname{atanh}((v+b^2)/c^2).\quad}       \tag{4}
\]
证明。凸性给 \(P(y)\le(1+y^m)/2\)，所以 \(p_0+p_m\ge2c\)。将 \(k,m-k\) 配成一对，\(y\ge1\) 时对 \(2g-1\) 的各项非负，\(y\le1\) 时同为非正。于是 \(|p_m-p_0|\le|2g-1|\)。令
\(z=E_{\widehat\nu}(p_m-p_0)^2/E_{\widehat\nu}(p_m+p_0)^2\)，则 \(z\le (v+b^2)/c^2\)。又
\[
 e^{J/2}=\frac{\sqrt{\pi_{00}\pi_{mm}}}{\pi_{0m}}
 \le\frac{\pi_{00}+\pi_{mm}}{2\pi_{0m}}=\frac{1+z}{1-z}.
\]
得 (4)。只用两个端点并取最佳平衡时取等。若 \(m\ge2\)，可以固定 \(c=1/4\)，将其余一半均匀分给内部 \(m-1\) 个计数。成本阈值 \(1/16\) 不随格步数变。无论 (3) 还是 (4) 给上端 \(U\)，同中心比较给
\[
          F''(\tau)\le h^{-2}\operatorname{arcosh}^2 e^{U/2}.
                                                                    \tag{5}
\]
在物理宽 \(h\) 固定时，单个长方形始终只跨两个格步。每臂的可删总数随 \(1/a\) 增长。

## 3　调权与真实代价

对 \(\mu=E u\) 直接求导有
\[
   \mu'(\lambda)=m\{\operatorname{Var}(K/m)+v\},\qquad
      m(c/2-b^2)\le\mu'\le m/2 .                                    \tag{6}
\]
下端用 \(E(K/m-1/2)^2\ge c/2\)。有限格有两个端点正权，\(\mu\) 从零严格增加到一。已知 \(\underline v\le\log O_i\le\overline v\) 时，根在 \([-\overline v,-\underline v]\) 中，前提是各 \(d_{k,S}\) 可由同一个随机排列的前 \(k\) 项给出。此时两端的逐前缀权分别单调，按对称先验比较即可。原空间有 \(B\) 根正向边和 \(M\) 个磁面时，可用 \([-2\beta B,\,2\beta(2B+M)]\) 包围 \(\log O_i\)。

固定一个排列时，只需累积 \(\sum_{i\le k}\log O_i\) 和两次带权求和，操作数 \(O(m)\)，可减去最大对数。各 \(k\) 均匀取子集时，顺序更新初等对称多项式并除 \({m\choose k}\)，时间 \(O(m^2)\)，存储 \(O(m)\)。这些是已读入 \(O_i\) 后每臂的计算量。给定计数后的物理场可由缩短的真实圆补入自由 Haar 变量生成。生成计数本身要按 (1)，不能预设它们服从先验。

固定配重和试词后另行验收，或对调权过程给统一包围。对称先验且仅两个极端有权时，\(|\lambda|\) 无界可让 \(v\to0\) 而 \(J\) 不变，这正是 (3) 的分母或 (4) 的 \(b^2\) 不可漏掉的原因。没有从 (6) 推出标签链的混合速度。
