# 容许稀疏压力尖峰的积分判据

沿用 [COST (19)](COST.md)、[AVERAGE](AVERAGE.md)、[JOINT](JOINT.md)。
这里不要求 \(b(x)\) 逐点趋零。所有压力都已减去同一裸参数的全无限密度，\(u=u_0e^x\)。
**充分条件。** 如果有一列 \(X\to\infty\) 同时满足
\[
 \boxed{\qquad
 \int_0^X b\le(0.7622+o(1))\log X,\qquad
 \int_0^X b\min(1,b)=o(\log X),
 \qquad}                                                       \tag{50}
\]
则每个指定支撑相有共同正隙。第二项允许无界尖峰，只限制高值总费用。
例如取任意非负函数 \(\omega(x)\to\infty\)，若
\[
 \liminf_{X\to\infty}\frac{1}{\log X}\int_0^X
                b(x)[1+\omega(x)\min(1,b(x))]\,dx\le0.7622,
\]
则 (50) 成立。只要求第一项、删去第二项时，目前仍有
[COST (17)](COST.md) 的严格 \(1/4\) 门槛。

## 1　将热谱最大值升到正确量级

反设无共同正隙。由 \(F'\le4b\) 有 \(Y=\Lambda(X)\le C\log X\)。
用 (19) 在 \([0,X]\) 上得到
\[
                   (1-o(1))\log X\le Y\le C\log X .               \tag{51}
\]
取子列 \(I(X)/Y\to c_*\le0.7622\)。
任意固定 \(\epsilon>0\) 上，(50) 给
\(\int_{\{b>\epsilon\}\cap[0,X]} b=o(Y)\)。
因此任意长为 \(o(Y)\) 的可测子集上，\(b\) 的积分也是 \(o(Y)\)，并且对此类长度一致。

取任意固定 \(h>0\)，在 \([h+1,X-h-1]\) 删去所有
\(\sup_{[x-h,x+h]} b>\epsilon\) 的 \(x\)。
被删去的总长度为 \(o(Y)\)。事实上每个这样的窗内有 \(v\) 满足 \(b(v)>\epsilon\)，
在 \([v-1,v]\) 有 \(b\ge e^{-4}\epsilon\)，因 \(e^{-4s}b(s)\) 非增。
故每个被删点在 \([x-h-1,x+h]\) 都收到至少
\(e^{-4}\epsilon\) 的高值积分，用 Fubini 即可。
沿列令 \(h_X\to\infty,\epsilon_X\downarrow0\) 充分缓慢，
保留的集合记 \(E_X\)。同时满足
\[
 |[0,X]\setminus E_X|=o(Y),\quad h_X=o(Y),\qquad
      \sup_{x\in E_X,\ |v-x|\le h_X} b(v)\le\epsilon_X .
 \tag{52}
\]

## 2　把平均限制到保留段

[AVERAGE](AVERAGE.md) 中所有形状、计数平均都改用 \(E_X\) 作积分域。
仍用整个 \([0,X]\) 的 \(\Lambda\) 与 \(Y\)，没有在每个分量重置归一化。
逐步核对如下。

* 固定任一紧形状及固定 \(h\)，(21),(22) 在 \(E_X\) 上照常成立。
  此时 \(\int_{E_X}{\cal L}_h=O_h(Y)\) 只用
  \(\int_0^X b=O(Y)\)、\(\int_0^X M\le I(X)+F(0)/4\)。
* 固定平移 \(s\)，在换元中保留 \(E_X\cap(E_X+s)\)。两个差集的长度均为 \(o(Y)\)。
  在原变量那一侧用 \(HA=O(1)\)；
  另一侧用 \(H(x-s)A(x)=O(1)\)，由 \(x-s\in E_X\) 处扩大的紧形状界可得，计数亦然。
  在交集上 \(d_s(x)=\Lambda(x)-\Lambda(x-s)=O_s(\epsilon_X)\)。
  原证明将 \(HA\) 换成一的误差仍为 \(o(1)\)。
  为核对主项，先在 \([0,X]\cap[s,X+s]\) 积分 \(d_s\)。
  \(\Lambda'\le4b\)，端部固定长度上的 \(\int b=o(Y)\)，故得 \(sY+o(Y)\)。
  限制到交集，所丢的 \(|d_s|\) 积分至多
  \(4\int_0^{|s|}\int_{B-r\,\mathrm{sgn}(s)} b\,dx\,dr=o(Y)\)，
  这里 \(B\) 表示丢掉的集合，平移后仍在 \([0,X]\) 内计。
  只用每个平移后集合长度仍为 \(o(Y)\)，不需其邻域也是小集。
  因而 (23),(24) 的系数恰为一。
* (25) 对每个固定左端位置 \(\tau>0\) 所需的误差
  \(C_\tau b(x+\log\tau)\) 在 \(E_X\) 一致趋零。计数比较和 (26),(27) 因此都保留。
  (28),(36) 的误差由 \(O(\epsilon_X\int_{E_X}({\cal L}_h+b(x-h)))=o(Y)\) 代替。
  在 (29) 中 \(H Z_x(\mathbf1)b(x)\) 的积分仍不超过 \(I(X)\)。
  [JOINT](JOINT.md) 不需 (31) 的小时间余项上端。

所以 (40) 原证明在这列上仍给 \(c_*>0.7622\)，与 (51) 后的选择矛盾。
