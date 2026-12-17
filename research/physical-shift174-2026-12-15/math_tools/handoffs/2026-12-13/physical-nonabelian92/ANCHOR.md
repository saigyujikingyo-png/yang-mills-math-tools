# 全边更新与只钉一张原片的单基点比较

本页允许在锚片之外更新**全部**原边，包括每条时间键。
代价是一个固定但未优化的大幂次，以及在所有读数上只对低频段的比较。
对 [BRIDGE](BRIDGE.md) 需要的预测，可由原热核自己控制舍弃的部分。
取 [CUBE](CUBE.md) 的群，轴 4 为时间。所有时间位置均以格步计，物理长度另以 \(a\) 换算。
给定任意锚 \(U=X_0\) 的真实条件律，写 \(J\) 为其余全边。
在自由边上令
\[
 {\cal C}X=(C_U X,A_U^* X),\qquad H={\cal C}^*{\cal C},\qquad
 D_J=\beta^{-1/2}\nabla_J,\quad A=D_J^*D_J .
\]
这里 \(U\) 在 \(C_U,A_U^*\) 下标内指当前完整原场，\(X\) 以零补到冻结边。
\(C_U\) 仍对每张面只用同一个正向基点。由于
\(\|C_U\|^2\le24,\ \|A_U\|^2\le16\)，有 \(H\le40 I\)。

## 1　每条回推路径只经过两层可能受钉值影响的方阵

用 [PROPAGATION](PROPAGATION.md) 的 \(m(y),h(y)\)。有一份不同于 (N24) 的回推，
\[
  m(y)\le C\left[\max_{|z-y|_1\le2}h(z)
         +\max_{\delta\in{\cal D}}m(y+4+\delta)\right],
  \qquad
  {\cal D}=\{0,\pm i,i-j:1\le i,j\le3\}.                          \tag{N35}
\]
\(4\) 作为位移指时间正方向。先用 \(y+4\) 的散度解出 \(X_4(y)\)，
其余边都从下一层出发，空间位移为零或 \(-j\)。
再从 \(i4\) 面解出 \(X_i(y)\)，代入刚才对 \(X_4(y),X_4(y+i)\) 的估计。
此处不要求横向约束成立。式 (N35) 的每次回推恰好向未来一层。

固定一个只依赖群的充分大整数 \(r\)，时间周期至少 \(r+2\)。
考虑从 \(y\) 开始、共 \(r\) 个点的所有 (N35) 路径 \(\gamma\)。
若 \(z\) 的时间为 \(0\) 或 \(-1\) 模时间周期，就从路径的检测列表删去此点。
剩余列表 \(\gamma'\) 的每个 [CUBE (N21)](CUBE.md) 均只用自由边，
且所删点数至多二。定义
\[
                 W_y=\min_\gamma\max_{z\in\gamma'}\sigma_z^2 .
\]
它只读一个固定大小的自由边集 \(\Lambda_y\)。
在每个 \(\gamma'\) 可挑出至少 \(\lfloor(r-2)/2\rfloor\) 个方阵的 24 边集两两不交，
因为各自只读连续两层起点的边。用 (N23) 中的**积 Haar** 小球界，并对有限条路径求和，
\[
 \operatorname{vol}_{\Lambda_y}\{W_y<u\}
     \le C_r u^{\alpha\lfloor(r-2)/2\rfloor/2},\qquad
               \int W_y^{-1}\,d{\rm Haar}_{\Lambda_y}\le C_r .
\]
最后选 \(r\) 使指数严格大于一。取每步实现 (N35) 最大值的前驱，
沿路总有一点 \(\sigma_z^2\ge W_y\)。用 (N22) 的局部形式再回推，
按出边求和即得
\[
                   \operatorname{diag}(W_y I)\preceq C_r H.        \tag{N36}
\]
因为 \(r\) 固定，重叠数只进常数。上述结论对每个冻结锚值都成立。

## 2　配置空间高导数只付固定幂

存在整数 \(k\ge1\) 及常数 \(C\)，只依赖群与表示，使每个光滑 \(v\) 满足
\[
 \boxed{\quad
 E\langle D_J v,H^{-1} D_J v\rangle
          \le C\beta^{2k}\langle v,A(1+A)^{2k} v\rangle .\quad}     \tag{N37}
\]
证明中取 \(2k>\sup_y D|\Lambda_y|\) 即可，其中 \(D\) 是群维数。
用各边的固定不变正交标架 \(Y_j\)，记 \(D_j=\beta^{-1/2}Y_j\)，
\(D_I\) 表相应有序积，\(N_l(v)=\sum_{|I|=l}\|D_I v\|^2\)。

固定 \(\Lambda_y\) 外的边，令 \(\rho\) 为这一区域内的条件密度。
对 \(Z=D_jv\)，其中 \(j\) 属于 \(y\) 的一条自由出边，
用 (N36) 前的逆矩和紧群上的有限维 Sobolev 上界，
\[
 \begin{split}
 E_{\Lambda_y}|Z|^2/W_y
  &\le C\|Z\sqrt\rho\|_\infty^2
   \le C\sum_{l\le k}\sum_{|I|=l,\ I\subset\Lambda_y}
             \|Y_I(Z\sqrt\rho)\|_{L^2({\rm Haar})}^2\\
  &\le C\beta^{2k}\sum_{l\le k}\sum_{|I|=l,\ I\subset\Lambda_y}
                              E_{\Lambda_y}|D_I Z|^2 .
 \end{split}
\]
中间一步可在每张紧支撑局部图上以 Fourier 反演和 Cauchy 验证，
用到 \(\int_{\mathbb R^d}(1+|\xi|^2)^{-k}d\xi<\infty\)。
最后一步因每个 \(l\) 阶标架导数
\(|Y_I\sqrt\rho|\le C_l\beta^l\sqrt\rho\)，原作用中接触一根边的面数固定。
求和时末指标 \(j\) 确定了 \(y\)，故上端为 \(C\beta^{2k}\sum_{l=1}^{k+1}N_l(v)\)。

下面核对高导数常数与体积无关。对任一固定 \(l\ge1\)，
\[
 N_l(v)\le C_l\langle v,A(1+A)^{2l-2} v\rangle .
\]
起始 \(N_1(v)=\langle v,Av\rangle\)。
乘积群的 Laplace 逐因子与不变标架对易，漂移为 \(\sum_j(Y_j S)Y_j\)。
故 \([A,D_i]=\sum_j b_{ij}D_j\)，各 \(b_{ij}\) 及固定阶导数一致有界，
只有同边或共面标号出现，且只读固定邻域。
按乘法法则展开 \([A,D_I]\)，每项保留一个被替换的 \(D_j\)，
其余导数或作用在局部系数上或仍按原顺序操作。
因此
\[
      \sum_{|I|=l}\|[A,D_I]v\|^2\le C_l\sum_{u=1}^l N_u(v).
\]
具体地，每个输出指标组 \(I\) 的非零项数有界。
反向固定一个留下的有序指标组和其中的 \(j\)，原先被替换的标号以及所有作用到系数上的标号
都必须在 \(j\) 的固定邻域，重新插入方法也只依赖 \(l\)。
这保证按所有 \(I\) 合并时重数有界。
于是
\[
 N_{l+1}(v)=\sum_{|I|=l}\langle D_I v,A D_I v\rangle
        \le C_l\left(\sum_{u=1}^l N_u(v)+N_l(Av)\right)
\]
由一次交换和二次 Young 不等式得出。归纳即证，再用 (N36) 的逆序得 (N37)。

## 3　有限范围动力学

置 \(b_\beta=\lceil \beta^{2k+1}\rceil\)，取正生成元
\[
             M=D_J^*\big[I-(I-H/41)^{b_\beta}\big]D_J .
\]
与 [SLAB 第 4 节](SLAB.md) 相同，它是保真实条件律的自伴扩散，
系数只涉及 \(O(b_\beta)\) 步。不论固定整数 \(k\) 多大，
十月调参下该系数的物理范围趋零。这里没有把依赖大幂次的渐近结论当作低成本数值算法。
由 \(1-(1-x)^b\ge bx/(1+bx)\)，
用 (N37) 和 [DYNAMICS 第 3 节](DYNAMICS.md) 的同一对偶得
\[
    \boxed{\qquad
         A/[1+C\beta^{-1}(1+A)^{2k}]\preceq M\preceq A .
          \qquad}                                                   \tag{N38}
\]
对偶时可先在 \(A\) 的有限本征展开上取检验 \(v\)，再逼近有界谱函数的极值。
因此对任意 \(t>0\)，以 \(Q_t(X)=tX/(1+tX)\) 记亏量，
\[
    0\preceq Q_t(A)-Q_t(M)
         \preceq C'\beta^{-1} I+\mathbf1_{(1,\infty)}(A).           \tag{N39}
\]
只需在 \(x\le1\) 与 \(x>1\) 分开比较 (N38) 下端的标量函数。
这里未将 \(Q_t(M)\) 视作 \(A\) 的谱函数。

\(M\) 与非锚顶点的规范变换对易。对相应不变读数，\({\cal C}D_J v\) 的散度分量
在所有非锚顶点恰为零，因而实际输入只含一套面微分和锚上的散度。
中间矩阵仍须按完整 \(H\) 构造。

## 4　普通预测的高频尾由真实时间信息支付

现在取 [BRIDGE](BRIDGE.md) 的整圆。记物理空间体积 \(V_3\)，
\(s\ge2\tau,\ \tau\le t_i\le s/2\)，固定 \(\tau>0\)。
\(f_i\) 是 (N15) 的原锚预测。令 \(b\ge1,\ d=ab\le\tau/4\)，
\(F_{-+}\) 为用 \(X_{t_i-d},X_{t_i+d}\) 联合预测的同一目标。
在固定原锚与噪声后可把 \(F_{-+}\) 作为 [CUT 第 4 节](CUT.md) 的外部近似，
故
\[
 \begin{split}
  \langle f_i,Q_{T(b)}(A) f_i\rangle_*
  &\le \|f_i-F_{-+}\|_*^2\\
  &= I(U:X_{t_i-d},X_{t_i+d})-I(U:X_{t_i})\\
  &= A_s(t_i-d)-A_s(t_i)+A_s(s-t_i-d)-A_s(s-t_i)-A_s(s-2d)\\
  &\le C_\tau d\,V_3 .                                             \tag{N40}
 \end{split}
\]
这里 \(A_s(v)\) 是 BRIDGE 第 3 节的热核余量，与扩散 \(A\) 分开。
第一个等号由原转移的 Markov 性，给定左右两片后中片不给锚新增信息，
所以 \(f_i\) 是 \(F_{-+}\) 的正交投影。最后一行用该余量非负、非增及离散凸性，
见 [THERMAL 第 1 节](../physical-stein91/THERMAL.md)。
对 \(x\ge\tau\) 用 \(x-d\) 以前长至少 \(\tau/8\) 的割线控制
\(A_s(x-d)-A_s(x)\)。割线可取在 \(\tau/2\) 以上，故其总代价至多
\(S_{\lceil\tau/(2a)\rceil a}\le C_\tau V_3\)，由 [矩形上端 (Q1)](../../2026-12-12/physical-axis84/RECTANGLE.md)。
这一步对所有充分细的格一致。

由 \(T(b)\ge c b^2\)，(N40) 还给
\[
 \frac1{V_3}\langle f_i,\mathbf1_{[La^2,\infty)}(A) f_i\rangle_*
                 \le C_\tau(L^{-1/2}+a),\qquad L\ge1 .             \tag{N41}
\]
对 \(L\) 足够大取 \(b=\max(1,\lceil1/(a\sqrt L)\rceil)\)，较小固定区间的 \(L\)
直接用 \(\|f_i\|_*^2\le2C_\tau V_3\)。
特别，(N39) 与 (N40) 的 \(b=1\) 给
\[
 \boxed{\quad 0\le
 \frac{\langle f_i,[(I+tM)^{-1}-(I+tA)^{-1}] f_i\rangle_*}{V_3}
              \le C_\tau(\beta^{-1}+a) \quad(t>0).\quad}           \tag{N42}
\]
这是对原预测的一致绝对误差。若固定形状上 \(S_s/V_3\) 有正下端，
则 (N15) 的归一比也可直接替换，因为 \(p_i\ge S_s\)。
若此下端为零，可先固定形状使用无误差的 \(B=M\) 版 (N16)。
沿每个使 \(S_s/V_3\to0\) 的子列，固定该 \(s\) 的上端已自动成立。
未作不同温度之间的相对误差外推。

综上，真实预测在人工物理时间的极限只涉及 \(A\) 的 \(O(a^2)\) 频率，
单基点的非阿贝尔更新能在这部分替换全边扩散。
(N41) 是高频尾上端。仍缺能把正比例预测权重从 \(o(a^2)\) 频率推开的低频下端。
