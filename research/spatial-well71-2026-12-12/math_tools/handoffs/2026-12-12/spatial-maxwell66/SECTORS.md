# 只保留有限端点表示的开路矩界

给定[真实整圆和时间规](LINES.md)，取从同一顶点到同一顶点的有限条空间路 \(\gamma\)，这里指所有路的起点相同、终点相同，两个点允许不同。每条路内部无重复无向边。路与路之间可以复用边。给每条路固定概率 \(p_\gamma\)。记
\[
  M(X)=\sum_\gamma p_\gamma\rho(X_\gamma),\qquad
  a_e=\sum_{\gamma\ni e}p_\gamma,\qquad
  {\cal R}=\sum_e a_e^2.
\]
各路长度至多 \(A\beta\)，其中 \(A\) 固定。对齐两端点在时间跨度 \(v\) 上的真框架，取 \(1\le v<T\)。则对全部整数 \(p\ge1\)，
\[
     \boxed{\quad \|M(X_0)-M(X_v)\|_{L^{2p}}
                   \le C_{G,A}\sqrt{p v {\cal R}/\beta}.\quad}       \tag{49}
\]
上下两层仍按原场抽取。权重不随场值选择。本式没有 (11) 的端点对数，也没有每条路分别计算一次再相加的代价。

## 1　把随机量放入解析核

沿用 (13) 的实 Gaussian 空间、酉等变缩放投影 \(R\)、单边系数 \(\alpha\) 和半核 \(v_X(z)\)。令 \(g\) 为 \(M\) 某个实坐标的环境延拓，每个矩阵换成 \(R\)，逆边取伴随，每条路再乘 \(\alpha^{-|\gamma|}\)。由于长度约束及 \(\alpha\ge1-C/\beta\)，乘子一致有界。由逐边望远镜
\[
           \bar g(X)=M(X)_{\rm coord},\qquad
                     {\rm Lip}(g)^2\le C_{G,A}{\cal R}.
\]
第一式逐路用各边独立的噪声；第二式先对同一边累加全部命中率，再对各边使用 Cauchy。函数有界，可取复参数 \(t\)。考虑两族特征
\[
 A_t(X,z)=v_X(z)\exp\{\tfrac t2(\bar g(X)-g(z/\sqrt\beta-X))\},
                 \qquad B_t(X,z)=A_{-t}(X,z).
\]
不除归一因子。用 \({\cal H}(t)=A_{\bar t}^*B_t\)，并在核两端夹入磁半权及电常数，等价于把半权并到两个特征算子中。这样
\[
 {\cal H}(t)(X,Y)
   =B(X,Y) E_\xi e^{t D(X,Y,\xi)},\qquad
 D=\tfrac12[\bar g(X)-\bar g(Y)+g(X+\xi/\sqrt\beta)-g(Y+\xi/\sqrt\beta)],
\]
其中 \(B\) 为未投影真实一步，\(P\) 为全顶点投影。\({\cal H}(t)\) 为整函数且 \({\cal H}(0)=B\)。因而
\[
 L(t)=\frac{\operatorname{Tr}({\cal H}(t)^v P B^{T-v})}
                       {\operatorname{Tr}(P B^T)}
\]
是原开臂平行框中 \(\sum_{j<v} D(X_j,X_{j+1},\xi_j)\) 的矩母函数，每步使用独立 \(\xi_j\)。把臂上实际时间键沿顶点逐一消去，全部剩余规变集中在未动补弧，给出此同一积分。条件于实际场，和的均值恰为两端 \(\bar g\) 的差。故 \(L^{(2p)}(0)\) 上控所求单坐标偶矩。这里未用有符号投影去比较逐点指数。

## 2　有限电荷投影只用于 Taylor 系数

对两个端点的局部规群取有限维实表示 \(\sigma\)，由复矩阵左右乘对应的实线性作用给出，维数只依给定表示。其余顶点在 \(\sigma\) 上平凡。若两端相同就限制到同时作用。环境标准 Gaussian 的分布在所有顶点规变下不变。将同一次规变作用于 \(X,Y,\xi\)，上式 \(D\) 是一个按 \(\sigma\) 变换的矩阵的实坐标。因此 \({\cal H}^{(j)}(0)\) 在算子共轭作用下的线性张成只含 \(\sigma^{\otimes j}\) 及其复化中的类型。这也可直接对 \(D^j\) 的全部 \(j\) 重坐标积分得到。高斯的平移未改变这项协变性。

令 \(\Pi\) 是全顶点规群中 \(\bigoplus_{j=0}^{2p}\sigma^{\otimes j}\) 所有不可约类型的等型投影，含平凡型。它对同类型的**全部重数**保留。由乘积表示的分解，给定从平凡型出发、总阶数至多 \(2p\) 的任意导数乘积，它在每一步后都落在 \(\Pi\) 内。也即
\[
 L^{(2p)}(0)=L_\Pi^{(2p)}(0),\qquad
 L_\Pi(t)=\frac{\operatorname{Tr}((\Pi{\cal H}(t)\Pi)^v P B^{T-v})}
                              {\operatorname{Tr}(P B^T)}.            \tag{50}
\]
从右侧 \(P B^{T-v}\) 开始读即可。等式不宣称非零 \(t\) 处两个函数相等。

由紧群矩阵元正交，\(\Pi=\int \chi(g){\cal U}_g\,dg\)，
\(\chi=\sum_\lambda d_\lambda\bar\chi_\lambda\)，\({\cal U}_g\) 为顶点规变。其绝对上端为
\(\sum_\lambda d_\lambda^2\le C_G^{2p}\)，因为各不可约至少出现一次，维数之和至多 \(\sum_{j\le 2p}(\dim\sigma)^j\)。虽然整个规群随格点数变化，除端点外的类型全平凡。

## 3　同侧控制

设 \(R=A_{\bar t}^*A_{\bar t}\) 或 \(B_t^*B_t\)，均已含磁半权。由 (13) 的同侧 Cauchy 及实 Gaussian 集中，逐点有
\[
              |R(X,Y)|\le
      \exp\{(\operatorname{Re}t)^2 {\rm Lip}(g)^2/(2\beta)\}B(X,Y).
\]
虽然 \(R\) 未必与 \(\Pi\) 交换，在压缩本征基对每个向量用标量 Jensen，得到
\[
 \operatorname{Tr}(\Pi R\Pi)^T
    \le \operatorname{Tr}(\Pi R^T\Pi)
    \le C_G^{2p}
       \exp\{T|t|^2{\rm Lip}(g)^2/(2\beta)\}\operatorname{Tr}(P B^T).
\]
最后一步在规变积分中放开 \(\chi\) 的绝对值，逐项用非负未投影核支配，余下的 Haar 积分恰为全 \(P\) 的迹。核连续且对角积分有限，两种迹均可按核乘积积分。Schatten Hölder 先用于 \(\Pi A_{\bar t}^*B_t\Pi\)，再用于整个闭臂，给
\[
       |L_\Pi(t)|\le C_G^{2pv/T}
                      \exp\{v |t|^2{\rm Lip}(g)^2/(2\beta)\}.        \tag{51}
\]
取半径 \(\sqrt{2p\beta/v}/{\rm Lip}(g)\)，按 (50) 用 Cauchy 系数公式。\(v/T<1,\ (2p)!\le(2p)^{2p}\)，开 \(2p\) 次根即得 (49)。常值情形可直接验证。取固定个矩阵坐标作和，仅改变常数。
