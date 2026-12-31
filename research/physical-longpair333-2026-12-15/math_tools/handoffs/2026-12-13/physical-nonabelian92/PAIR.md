# 双侧预测与普通红外上端

这是推荐使用的入口。取 [POSTERIOR](POSTERIOR.md) 的同一只普通圆、同一后验扩散
\(Y=A_y/a^2\) 和同一 \(*\) 内积。真实锚 \(U=X_0\) 仍参与更新。
把单片预测换为锚左右**同时**读取的预测，
\[
 F_t=E[U\mid Y_r,X_t,X_{s-t}]-E[U\mid Y_r],\quad
 L_t=\|F_t\|_*^2,\qquad 0<t\le s/2 .
\]
在 \(s/2\) 两片重合，只读一次。对任意固定物理距离 \(0<\tau<s/2\)，置
\[
 \begin{split}
   T_s&=\frac{16(s/2-\tau)^2}{15\pi^2},\qquad
   d\rho_\tau(x)=\frac1{V_3}\langle F_\tau,d{\bf E}_{Y}(x) F_\tau\rangle_*,\\
   {\cal G}_{s,\tau}&=\int_{[0,\infty)}(1+T_s x)^{-2}\,d\rho_\tau(x)
     =\frac{\|(1+T_s Y)^{-1}F_\tau\|_*^2}{V_3}.
 \end{split}                                                       \tag{N48}
\]
\({\bf E}_{Y}\) 是谱投影。量 \({\cal G}\) 还依赖空间盒、裸参数和格距。
它保留全部 \(r\) 的高斯报告，按各自真实后验作平衡更新。
取 \(V_3\) 为物理三体积，\(S_s\) 为原真空归一**普通**对数热迹。
只要 \(S_\tau/V_3\) 一致有界，在每个固定 \(s>2\tau\) 上有
\[
 \boxed{\quad
 \limsup_{a\downarrow0}\left[\frac{S_s}{V_3}-{\cal G}_{s,\tau}\right]\le0 ,
       \qquad \rho_\tau([0,\infty))\le2 S_\tau/V_3 .
       \quad}                                                       \tag{N49}
\]
在十月原调参上，同一个上端还可以将 \(Y\) 换成
[POSTERIOR 第 4 节](POSTERIOR.md) 的 \(M_y/a^2\)。
非锚边有两种选择，一套正向单基点面微分加锚散度，或每根边分别使用三个以上邻面的两基点差。
二者都完整更新真实锚，并保留原后验。前者需要紧单李代数，后者只需紧无中心李代数。

## 1　反向条件期望

设 \({\cal O}_t\) 包含报告和闭弧 \([t,s-t]\) 里的空间片及该弧内部的所有时间键。
以 \(P_t\) 表示在已给定报告的平衡概率上，给定 \({\cal O}_t\) 的条件期望。
令 \(m=E[U\mid Y_r]\)。原局部作用把弧内外通过两端片连接，
锚势只在另一弧中，故对每个 \(r,y\)
\[
        F_t=P_t(U-m),\qquad P_u F_t=F_u\quad(t\le u\le s/2).
\]
条件预测从近锚往远锚是反向鞅。于是
\[
 \langle F_t,F_u\rangle_*=L_u,\qquad
 \|F_t-F_u\|_*^2=L_t-L_u .
\]
由 [BRIDGE 第 2、3 节](BRIDGE.md) 的高斯积分和原弧核，
\[
             L_t=I(U:X_t,X_{s-t})=S_s+2A_s(t)-A_s(2t).
\]
取 \(A_s(s)=0\)，与原对角核的定义一致。
所以 \(S_s\le L_{s/2}\le L_t\le2 S_t\)。

对于任意固定 \(\tau<u\le s/2\)，从 \(F_\tau\) 到 \(F_u\) 的最近距离为 \(u-\tau\)。
[POSTERIOR (N45)](POSTERIOR.md) 的权取到两张源片的最短距离，
两张目标片上均截到相同平台，其余不变。
依该页 (N46) 的连续波论证，对任一谱矩阵极限，
令 \(\rho\) 为第一对角测度，\(v^2=5/4\)，得
\[
 \lim L_u/V_3
   \ \le\ \int\left|\psi\!\left(\frac{u-\tau}{v}\sqrt x\right)\right|^2d\rho(x)
   \ \le\ \int\left[1+\frac{16(u-\tau)^2}{15\pi^2}x\right]^{-2}d\rho(x).
                                                                    \tag{N50}
\]
因为交叉矩就是 \(L_u/V_3\)，作一次 Cauchy 后可除去同一因子。
若该因子趋零则自动成立。取 \(u=s/2\) 得 (N49)。
此处 \(\psi\) 在无穷处的取值为零。全部结论在固定 \(s\) 先细化，无需把有限格当作具有严格波锥。

对于有限格还可用 [CUT](CUT.md) 的单端式。报告势只添单边项，
取任意源的 \(w_b\) 即可。外侧 \({\cal O}_{t+ab}\) 可读自由边与截断互不相交，故
\[
           \langle F_t,Q_{T(b)}(A_y) F_t\rangle_*
                 \le L_t-L_{t+ab}\le C_\tau a b V_3 ,
           \qquad \tau\le t<t+ab\le s/2 .                          \tag{N51}
\]
末项用 \(A_s(2t)\) 非增及其在 \([\tau,s/2]\) 上的割线估计，
同 [ANCHOR (N40)](ANCHOR.md)。须用 \(S_{\tau/2}/V_3\) 的固定形状上端。
例如 \(b=1,\ t=\tau\) 时这就核对了把 (N47) 传给双侧预测所需的高频误差。
对固定 \(s,\tau\)，在归一化内积 \(V_3^{-1}\langle\cdot,\cdot\rangle_*\) 下，
\((1+tM_y)^{-1}F_\tau-(1+t A_y)^{-1}F_\tau\) 对 \(t>0\) 一致趋零。
因此两套谱测度对每个连续的紧化半轴测试都有相同极限。
直接用任意 \(z>0\) 的 \((1+zx)^{-1}\) 即可，因不同 \(z\) 的有限乘积可作部分分式，
重根用极限，所得代数在紧化半轴上分点且含常数。

## 2　可直接接物理表的充分条件

固定十月历史和上游 [第 89 轮的实形状极限](../physical-real89/LIMIT.md)。
例如取 \(\tau=2,\ s>4\) 为偶数，空间边 \(T_*=2^{23}s\)，\(V_3=T_*^3\)。
同一裸参数在这只辅助圆上运行。
设 \(\underline{\cal G}(s)=\liminf_{p,N\to\infty}{\cal G}_{s,\tau}\)，
\(p\) 是原历史的物理盒标号。则
\[
 \boxed{\quad
      s^3\underline{\cal G}(s)\le 2^{-69}\log2
        \quad\Longrightarrow\quad
      \Delta_\xi\ge 3/(2^{19}s)\quad\hbox{对所有指定支撑相}.
 \quad}                                                            \tag{N52}
\]
这是一次固定形状检验。因为 (N49) 使普通极限的 \(S_s\le\log2\)，
由 [第 89 轮 LINEAR (1)](../physical-seed89/LINEAR.md) 即得。
所用初端有界性来自 [第 84 轮矩形 (Q1)](../../2026-12-12/physical-axis84/RECTANGLE.md)。
也可只求
\(\liminf_{s\to\infty}s^3\underline{\cal G}(s)=0\)。
因此只需一份固定近锚预测在均值为 \(2T_s\) 的人工物理时长上的 Gamma 平均自相关，
每物理三体积沿一列低温盒为 \(o(T_s^{-3/2})\)。
这里随 \(s\) 改变的是原热圆、盒长和后验律，不能把一只固定小盒上的长时间收敛代入。

若只看无限空间普通热压 \(p(s)=P(s,\infty,\infty,\infty)\)，
用 [第 84 轮压强传递](../../2026-12-12/physical-axis84/PRESSURE.md)
或 [第 89 轮实表](../physical-real89/LIMIT.md) 的同一原限序，
\[
                  s^4 p(s)\le
            s^3\liminf_{R\to\infty}\liminf_{N\to\infty}{\cal G}_{s,\tau} .
                                                                    \tag{N53}
\]
这里只在 \(V_3=R^3\) 上取右侧，先固定 \(s\)。
特别，非零的红外 \(s^4p(s)\) 下端要求这份局部预测的后验自相关至少维持相应的 \(s^{-3}\)
量级。仅有 \(s^4p(s)\to0\) 不在此处直接推出质量间隙。

## 3　无共同正隙时的非阿贝尔低谱证据

在 (N52) 的固定长宽比中，若没有共同正隙，则对每个 \(\varepsilon>0\)
以及所有充分大的 \(s\)，
\[
 \boxed{\quad
 \liminf_{p,N\to\infty}
     \rho_\tau\left(\left[0,\,
       \left(\frac{v(3/2+\varepsilon)\log s}{s/2-\tau}\right)^2
                                      \right]\right)
        \ge 2^{-70}(\log2)s^{-3} .
 \quad}                                                            \tag{N54}
\]
同一结论可对第 1 节两种面更新取谱测度。
若群连通，原全边 \(A_y\) 在有限格上只计严格正频率。
两种面更新也如此。由 (N38) 或 (N9) 在后验上的版本，
其核与 \(A_y\) 的核相同。

证明。将 (N50) 中的检验改为 [第 67 轮 (824)](../../2026-12-12/bulk-seven67/WAVE.md)
的 \(\cos(L\sqrt{x-\lambda})/\cosh(L\sqrt\lambda)\)，
\(L=(s/2-\tau)/v\)。其在 \([0,\lambda]\) 上模长至多一，
高频端平方至多 \(4e^{-2L\sqrt\lambda}\)。
必要时先在原扩散上取谱矩阵极限，再用 (N51) 后的谱测度等价。
因此每份极限的
\(\rho([0,\lambda])\ge S_s/V_3-8 C_\tau e^{-2L\sqrt\lambda}\)，
其中 \(S_\tau/V_3\le C_\tau\)。
由 [LINEAR (2)](../physical-seed89/LINEAR.md) 有
\(S_s>\log2\)。先把 \(\lambda\) 取为 (N54) 的窗端中
\(\varepsilon\) 换成 \(\varepsilon/2\)，误差为 \(O_\tau(s^{-3-\varepsilon})\)。
再在有限格测量稍大的开窗，按弱收敛开集下界即证。
这针对每个固定 \(s\) 上的每一极限点，故给下极限。

## 4　不拟合预测的等价平衡读法

记 \(P=P_\tau\)，固定 \(r,y\)。以 \(K=(1+T_sY)^{-1}\) 记一次指数时长更新。
则
\[
    \|K F_\tau\|^2_{L^2(\mu_{r,y})}
       =\langle U-m,P K^2 P(U-m)\rangle_{L^2(\mu_{r,y})}.
\]
\(P\) 正是保留外侧、将经过真实锚的长 \(2\tau\) 弧按给定报告及两端片的条件律重抽。
故可在同一后验平衡出发点先重抽短弧，做两次独立时长更新，再重抽短弧。
原始锚与最后锚的内积减去两份独立后验锚的内积，其期望等于上式。
也可从同一平衡场独立作两路，每路先 \(K\) 后 \(P\)，取两路末锚的内积再扣独立均值项。
最后对 \(y,r\) 使用 (N48) 的真实权。
这是精确恒等式，不要求训练预测器。
必须支付后验平衡、真实短弧条件抽样、高斯积分尾和统计误差。
未在生产格上实测 (N52) 或排除 (N54)。
