# 阿贝尔群的真圆，任意体积及整个 \(\gamma<1/2\) 范围

若 \(G\) 为任意固定正维紧连通阿贝尔群，则 [LIFSHITZ (14)](../physical-rigid103/LIFSHITZ.md) 在
\[
 \log(1+\beta)/\log s\to\gamma\in[0,1/2)
\]
下三项均成立。时间周期及体积与原稿相同，不给邻片钉值。这里用到阿贝尔性两次，一次在面系数展开，一次在小曲率的闭合。

## 1　小角线性泛函的联合指数界

写 \(G=\mathbb R^r/(2\pi\mathbb Z)^r\)。忠实 Wilson 作用的单面权为
\[
  K(x)=e^{\beta(P(x)-1)},\qquad
  P(x)=\sum_\nu c_\nu\cos(\nu\cdot x),\quad
  c_\nu>0,\quad \sum c_\nu=1 ,
\]
有限组 \(\nu\in\mathbb Z^r\) 生成整格。故 \(P\) 仅在单位元取 1，\(B=-P''(0)>0\)，\(\widehat K(n)\ge0\)，\(\widehat K(0)\ge c\beta^{-r/2}\) 于 \(\beta\ge1\)。令 \(\chi\) 为光滑周期奇函数，在单位元的固定小球内等于角坐标，在主立方边界附近为零。对任意确定面集 \(I\) 及向量表 \(t\)，
\[
 E_{\rm W}\exp\left(\sum_{p\in I} t_p\cdot\chi(U_p)\right)
 \ \le\ \exp\left(\frac C\beta\sum_{p\in I}|t_p|^2+
                                  C e^{-c\beta}|I|\right).        \tag{A1}
\]
每面有一个指数小的误差，不是每面一个固定因子。

**单面系数。** 记 \(F_t(x)=K(x)e^{t\cdot\chi(x)}\)。将证
\[
 |\widehat F_t(n)|\le e^{C|t|^2/\beta}(\widehat K(n)+r_{t,n}),\quad
       r_{t,n}\ge0,\quad\sum_n r_{t,n}\le C e^{-c\beta}.           \tag{A2}
\]
先取 \(|t|\le\kappa\beta\)，\(\kappa>0\) 足够小。把 Fourier 积分在主立方上换成 \(K(x)e^{t\cdot x-in\cdot x}\)，每个系数的绝对误差至多 \(C e^{-c_1\beta}\)，因修改远离唯一峰。将立方积分平移到 \(x-i\eta\)，\(|\eta|\le c_2\)。各边界侧面积分也至多 \(C e^{-c_1\beta}\)，只需逐轴平移时 \(|n|\le\nu_0\beta\) 或 \(n_j\eta_j\ge0\) 对每轴成立。前者取 \(\nu_0,c_2,\kappa\) 小，后者利用相位模不增。侧面远离单位峰的严格间隔可吸收所有小扰动。\(K\) 自己的整数 Fourier 积分平移没有侧面误差。

当 \(|n|\le\nu_0\beta\)，取唯一小解
\[
   \sum_\nu c_\nu \nu\sinh(\nu\cdot\eta)=n/\beta ,
\]
由左端在零处的导数 \(B\) 可逆。移后提出正因子
\(D=e^{\beta(P(-i\eta)-1)-n\cdot\eta}\) 和模一因子 \(e^{-it\cdot\eta}\)。余下积分为
\[
 I_t=\int_{[-\pi,\pi]^r}
       e^{\beta(P(x-i\eta)-P(-i\eta))-i n\cdot x} e^{t\cdot x}
                         \frac{dx}{(2\pi)^r}.
\]
振幅至多 \(e^{-c\beta |x|^2}\)，由
\(\sum c_\nu\cosh(\nu\cdot\eta)(1-\cos(\nu\cdot x))\ge c|x|^2\)。
相位在零处一次项相消，余量为 \(O(\beta |x|^3)\)。于 \(|x|\le R/\sqrt\beta\) 固定大 \(R\) 后，先用 \(|x|\le1/\sqrt\beta\) 给正下端，再用高斯尾控制外部，故
\(I_0\ge c\beta^{-r/2}\) 对充分大 \(\beta\) 一致，\(D I_0=\widehat K(n)\)。
对 \(|t|\le\sqrt\beta\)，将 \(I_t/I_0\) 展开至一次，一次项纯虚且模至多 \(C|t|/\sqrt\beta\)，余量至多 \(C|t|^2/\beta\)。纯虚来自 \(x\mapsto-x\) 时振荡密度复共轭。因此
\(|I_t/I_0|\le e^{C|t|^2/\beta}\)。较大 \(t\) 直接取高斯绝对值，固定因子由 \(|t|^2/\beta\ge1\) 吸收。这给低频区 (A2)，该区 \(O(\beta^r)\) 个绝对误差仍是指数小。

当 \(|n|>\nu_0\beta\)，取 \(\eta=d n/|n|\)，\(d>0\) 固定充分小。因 \(P(-i\eta)-1\le C d^2\)，平移后的积分上端为
\[
      C e^{C|t|^2/\beta+C\beta d^2-d|n|}
       \le C e^{C|t|^2/\beta-d|n|/2}.
\]
侧面和换函数的误差逐频只有 \(O(e^{-c_1\beta})\)。为求和，在 \(|n|\le e^{c_3\beta}\) 用该界，取 \(r c_3<c_1/2\)。更高频直接对原光滑函数分部积分 \(N>2r\) 次，界为
\(C_N(1+\beta)^N(1+|n|)^{-N}e^{C |t|^2/\beta}\)，由 \(1-P(x)\ge c|\chi(x)|^2\) 即得。此尾同样指数小。

若 \(|t|>\kappa\beta\)，同一分部积分界中 \(1+\beta\) 换成 \(1+\beta+|t|\)。将 (A2) 中的 \(C\) 放大，所有系数的绝对值之和也可纳入误差项，因为 \(|t|^2/\beta>\kappa^2\beta\)。紧区间 \(1\le\beta\le C_0\) 直接用这一分部积分粗界调常数。证得 (A2)。

**回到真场。** 展开各面 Fourier 级数，再对每条边 Haar 积分，只保留总整数流为零的项。用绝对值后逐面用 (A2)，对使用误差的面集 \(D\subset I\) 作并。给定 \(D\) 上的 Fourier 编号，余面系数的非负和等于删去 \(D\) 的配分带一个模一的相位插入，故至多为删面配分。原配分保留 \(D\) 上全取零编号，至少为 \(\widehat K(0)^{|D|}\) 乘删面配分。于是误差项总因子至多
\[
      (1+C\beta^{r/2}e^{-c\beta})^{|I|}.
\]
这给 (A1)。无需任何场独立假设。单纯逐频声称 \(\widehat F_t/\widehat K\) 一致有界会在大编号处出问题。

## 2　开立方内的实势

取边长 \(H\asymp a\) 的单个开边界格立方包住目标球和一圈磁面。在欧氏实余链上用正向胞及和平方内积。以 \(d_j\) 记从 \(j\) 到 \(j+1\) 的差分，置
\[
       \Delta_2=d_1 d_1^*+d_2^* d_2,\qquad
       L=d_1^*\Delta_2^{-1}.
\]
有
\[
        \|L\|_{\rm op}\le C H,\qquad
        \|L\|_{\rm HS}^2\le C H^3,\qquad
        d_1 L F=F\quad\text{若 }d_2 F=0.                            \tag{A3}
\]
一维有 \(H+1\) 顶点、\(H\) 边。点上的特征向量为
\(\cos(\pi j(x+1/2)/(H+1))\)，\(0\le j\le H\)，特征值 \(4\sin^2(\pi j/(2H+2))\)。非零者差分归一给边上的一组正交基。三维取张量积，混合项因余链符号相消，每个二胞方向至少两个坐标为正编号。故最低值 \(\ge c/H^2\)，逆迹至多 \(C\sum_{1\le|j|\le2H}H^2/|j|^2\le C H^3\)。用 \(L^*L\le\Delta_2^{-1}\) 得前两式。由 \(d_2\Delta_2=\Delta_3 d_2\)，三胞亦无零根，得最后一式。群的 \(r\) 个坐标独立使用此矩阵。

若所有磁面都在 \(\chi\) 等于角坐标的充分小固定球内，令 \(F_p=\chi(U_p)\)。因六面带符号和为 \(2\pi\mathbb Z^r\) 且模小于 \(2\pi\)，故 \(d_2F=0\)。于是 \(W_e e^{-i(LF)_e}\) 为平坦群连接，沿坐标树定规消掉，给标架满足
\[
     \sum_{e=xy}q(W_e,u_xu_y^{-1})^2\le C\|L F\|^2 .               \tag{A4}
\]
开立方不含绕圈。若一面离开小球，下面直接将该立方判为坏。

## 3　多球联合控制和首常数

在空间放 \(M\asymp V/a^3\) 个互隔十格的闭立方，边长 \(H\asymp a\)，每只包住一个目标球。对每个立方在中心片 \(X\) 自身的磁面上定义 \(F_i=\chi(U_p)\)，无论好坏均计算。用独立标准高斯 \(Z_i\) 写
\[
 E_{\rm W}\exp\left(\frac{c\beta}{H^2}\sum_i\|L F_i\|^2\right)
  =E_Z E_{\rm W}\exp\left(
      \frac{\sqrt{2c\beta}}H\sum_i\langle L^* Z_i,F_i\rangle\right)
  \le \exp[C M H+C M H^3 e^{-c'\beta}].                           \tag{A5}
\]
由 (A1)，高斯积分各特征值不超过 \(1/4\) 可按对数行列式用迹上控，这只需 (A3) 及充分小的 \(c\)。若 \(\beta\ge C_0\log s\) 且 \(C_0\) 固定足够大，右端至多 \(e^{C M H}\)。因此至少 \(M/4\) 只 \(\beta\|LF_i\|^2>C_1 H^3\) 的概率至多 \(e^{-c M H}\)。

另有至少 \(M/4\) 只各含一个大磁面的概率至多 \(e^{-c M\beta}\)，由 [TRANSFER (3)](../../2026-12-12/variance69/TRANSFER.md) 每只选一面、并集付 \((CH^3)^{M/4}\) 和选盒费用得到，取 \(C_0\) 足够大。两套电面在每立方内的总代价超过 \(C_2 H^3\) 的盒有 \(M/4\) 只以上的概率至多 \(e^{-c M H^3}\)，同用 (3)。取整数上整不影响结论。

这些测试读了尚未揭开的 \(X\) 边。最终在每个立方中定义只读外部的宽松事件 \(R_i\)，要求存在标架 \(u_x\)，使两套 \(Y^\pm\) 的全部边以及 \(X\) 的**非活动**边相对于 \(u_xu_y^{-1}\) 的总平方弦距乘 \(\beta\) 至多 \(C_3 H^3\)。由 (A4) 和时间面三角不等式，每只通过前三个检验的立方必然满足 \(R_i\)。所以满足 \(R_i\) 的立方少于 \(M/4\) 的原概率至多
\[
                     C\exp[-c M\min(H,\beta)].
\]
此时方可给定全部外部。各可用球照 [REFLECT §3](REFLECT.md) 的分母、分子及穿球面处理，逐球成功概率满足 (R5) 去掉反射费用的同一界。活动变量条件独立。照 [LIFSHITZ §5](../physical-rigid103/LIFSHITZ.md) 用坏事件概率相对于 \(e^{-D_s/2}\) 可忽略，得到第三项的首常数，对 \(V\) 不设上端。前两项亦可直接用同一组球。其余 \(\beta<C_0\log s\) 用原稿 \(\gamma=0\) 的证明。
