# 将二阶项的 J 八次方降为四次方

[SECOND (224)](SECOND.md) 还可加强为
\[
             \Delta=C_G\big[(J^2 L a)^2+(H/r_g)^2\big],
             \qquad J^2 L a\le c_0.                                \tag{252}
\]
具有共同小规时照旧去掉半径项。这个费用可以直接用于 [PULLBACK (231)–(237)](PULLBACK.md)。本页给出改进的两个原因。一个是对路径中的每个位移在所有粗点上同时求和，另一个是对站点误差先移位再比较速度。

## 1　按实际路径平均估计零背景微分

先在共同小规中，沿用 [SECOND](SECOND.md) 的 \(A_{s,i},v_s,F,S,d=Ha\)。定义 \(\delta_s^{\rm flat}(x)\) 为在所有细链接都等于一时对**相同方向** \(u\) 求得的去 \(w\) 均值站速度。它是 \(u\) 的平移等变线性函数。用
\[
                 \|b\|_w^2=\sum_s \sum_x w(x)|b_s(x)|^2 .
\]
另记 \(\|\cdot\|_{\rm av}\) 为将 \(w\) 换成补丁均匀平均的范数。则有
\[
 \begin{split}
      \|\delta^{\rm flat}\|_w+\|\delta\|_w &\le C J F,\qquad
      \|\delta-\delta^{\rm flat}\|_w \le C d J F,\\
      \|\delta^{\rm flat}_{s+L\hat i}-\delta^{\rm flat}_s\|_w
                                                        &\le C J\sqrt S,\\
      \|\delta^{\rm flat}_s(x)-x\cdot v_s/L\|_w
                                                        &\le C J^2\sqrt S .
 \end{split}                                                       \tag{253}
\]
第二、三行的范数均对 \(s,x\) 求和。

证明沿用 [REPLICA §1](REPLICA.md) 的
\(e_s(x)=\operatorname{avg}_{y,\pi}\sum_{\rm route}|u_e|\)。有
\[
                 \|e\|_w+\|e\|_{\rm av}\le C J F.                  \tag{254}
\]
确实先在每条路线的至多 \(C H\) 个非负项上作 Cauchy，再用实际 \(x,y,\pi\) 分布。把经过的各段放宽为从该段起点沿所用轴正负 \(2H+1\) 个确定步数。固定轴序和步数后，细边位置为 \(s+z'\)，偏移 \(z'\) 的模 \(L\) 余数概率至多 \(C L^{-4}\)。因为四坐标各由独立的起、止点相应坐标给出，加上确定平移，且无须再保留段内条件。故每一个位置按 \(s\) 求和的二次费用至多 \(C L^{-4}\sum_e|u_e|^2\)。乘 \(C H^2\) 即得 (254)。

令 \(\eta^0\) 表去补丁均匀均值的站速度。微分 [REPLICA §1](REPLICA.md) 的逐点最优方程并与平场比较，得
\[
  |\eta_s^0(x)-\eta_s^{0,{\rm flat}}(x)|
         \le C d\left[e_s(x)+|\eta_s^0(x)|
                                     +\operatorname{avg}_y|\eta_s^0(y)|\right].
\]
平场的逐点算子在均值零空间为恒等，原背景的误差每项多一个 \(Cd\)，路径前缀和端框架均在此上端内。由 (254) 先对均匀均值取范数，再对 \(w\) 取范数，并在 \(d\) 小时吸收，最后去 \(w\) 均值，得到 (253) 第一行。

由精确余数恒等式，
\[
  L^{-2}\sum_{e}|u_{e+L\hat i}-u_e|^2
     =\sum_{s,j} E |A_{s+L\hat i,j}(X,Y)-A_{s,j}(X,Y)|^2
     \le C S .
\]
最后加减两处 \(v\) 后用 (226)。对平场线性映射使用 (253) 第一行，得到第二行。

为证第三行，在每个 \(s\) 的路径上以 \(u_{x,j}-v_{s,j}/L\) 替代 \(u_{x,j}\)。平场常量输入的去均值解为 \(x\cdot v_s/L\)。在 (254) 的每个确定位移处，
\[
            \sum_s E|L u_{s+z',j}-v_{s,j}|^2\le C J^2 S .
\]
事实上先换成该细点所属居中 \(L\) 盒的粗均值，用 (227) 证明中的基本盒界和余数质量上端。两个粗均值之差再用 (226)，因为对固定 \(z'\) 是至多 \(C J\) 步的一致粗平移。乘 \(C H^2/L^2\) 后开方得第三行。这里对平场解直接用了逐点路径均值公式和去 \(w\) 均值的收缩。

## 2　对站点差分移位

沿用 [FRAME (222)](FRAME.md) 及 [SECOND (229)](SECOND.md)。现在 \(\|E_{\rm frame}\|_2\le C d J F\)。在与 \(v\) 的配对中，先将 \(\delta_s,\operatorname{Ad}_{Q_b}\delta_t\) 分别换成 \(\delta^{\rm flat}_s,\delta^{\rm flat}_t\)。再把 \(\Omega_x-I\) 换成
\(\phi_s(x)-\phi_t(x)+\sum_{r<L}A_{s+x+r\hat i,i}^{\rm link}-q_b\)。
由 (253) 第一行和 \(O(d^2)\) 的背景展开余项，总误差至多 \(C d^2 J F^2\)。这里 \(q_b\) 的贡献直接为零，因为两个平场速度分别有 \(w\) 均值零。

对 \(\phi_s(x)-\phi_{s+L\hat i}(x)\) 的项，先把粗差分移到 \(v_{s,i}\) 与平场速度的乘积上。比如
\[
  \sum_s\langle v_{s,i},\delta_s^{\rm flat}(\phi_s-\phi_{s+L\hat i})\rangle
     =\sum_s \left(\langle v_{s,i},\delta_s^{\rm flat}\phi_s\rangle
               -\langle v_{s-L\hat i,i},\delta_{s-L\hat i}^{\rm flat}\phi_s\rangle\right).
\]
固定 \(x\) 书写后再按 \(w\) 平均。对右乘的 \(\delta_t^{\rm flat}\) 项同样移位，差分仍只跨一个粗步。用 \(\|\phi\|_\infty\le C d\)、(226) 和 (253) 的前两行，全部站点项至多 \(C d J F\sqrt S\)。

剩余路径和的模只有 \(L a\)。此时再把两个平场速度都换成 \(x\cdot v_s/L\)，由 (253) 末行及 (226)，付 \(C L a J^2 F\sqrt S\)。主项正是 (230) 的路径项，按余数一阶矩为零的原证明仍只付 \(C L a J^2 F\sqrt S\)。注意 \(L a J^2\le dJ\)。因此
\[
        |\langle v,E_{\rm frame}\rangle|
                  \le C d J F\sqrt S+C d^2 J F^2 .
\]
由 (229) 的 \(\|P-v\|_2\le C d F\) 换回 \(P\)，用保留的 \(S/2\) 吸收交叉项，再加 \(\|E_{\rm frame}\|_2^2\) 和二阶的 \(\mathsf H_b^{-1}\) 费用，得到 \(1+C d^2J^2\) 的平方费用。不同局部小规的情形照 [SECOND §4](SECOND.md) 使用双交换子，在未分片前的算子上端可用 (245)。这就证明 (252)。
