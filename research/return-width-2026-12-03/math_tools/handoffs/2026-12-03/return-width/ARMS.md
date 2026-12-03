# 同一波的两臂及梯度费用

本轮使用 [return-current](../return-current/README.md) 的原作用和时间真空。先在空间周期各至少四的真空柱或无限格平移不变态上计算，不取普通热圆。记 \(0\le P\le I\) 为单片上规范不变函数的正转移，\(\delta=I-P\)。X 是中央片，Y、Z 是两邻片，已按真实时间键对齐。给定 X 后两臂独立同律。对有限中央空间边集 F，\(V_F(g)\) 是固定其余**全部原链接**后的平均条件方差。单侧只给全部过去和片内补集的量记 \(V_F^-(g)\)。下端与指数的条件域见 [原稿核查](AUDIT.md)。

## 1　原链接

令 \(g=Pf,\ v_f=\|f\|^2-\|Pf\|^2,\ a_e=E|\nabla_e g|^2\)。得到
\[
 \left(\sum_{e\in I}a_e^2\right)^{1/2}\le
 B_I v_f,\qquad
 B_I=\beta\sqrt{\max(3,2+(6+c_I)\beta)} .                       \tag{1}
\]
这里 \(c_I\) 是一条边与同组其他边共空间面的最大计数，按面计。全部边可用 12，同向平行边可用 4，互不共面用 0。推导时独立得到双臂分部积分，随后比对工作区的 seed23-explore 第 2 节，主体恒等式一致。以下收窄平行边常数，另在第 2 节推出高斯噪声版本。

先取有界 f 和有限组。对实权 \(w_e\)，给定两臂和组外链接，令
\[
 h=\sum_e h_e,\quad h_e=\beta w_e (Y_e-Z_e)\cdot X_e,\qquad
 \mathcal L=\Delta+\nabla U\cdot\nabla ,
\]
其中 U 是触及该组的 Wilson 正指数，梯度和拉普拉斯在单位三球乘积上。其余空间磁面与另一臂作为共同环境，条件归一微分抵消这些共同项。记 D 为 \(f(Y)-f(Z)\)，H 为 \((f(Y)+f(Z))/2\)。由给定 X 的独立性，
\[
 \nabla_e g=\tfrac{\beta}{2}E[D(I-X_eX_e^\top)(Y_e-Z_e)\mid X].
\]
乘 \(w_e\nabla_e\bar g\) 再积分，分部积分前 D 固定，H 亦与被积变量无关，得到
\[
      \sum w_e a_e=-\tfrac12 E[(\bar g-\bar H)D\mathcal Lh].
\]
在这个条件积分下，令 \(E_*\) 为只积该组边。两次分部积分给
\[
 E_*|\mathcal Lh|^2= E_*\left[\sum_e(3h_e^2+2|\nabla h_e|^2)
                         -\nabla^2 U(\nabla h,\nabla h)\right].
\]
这是球面线性函数 \(\nabla^2h_e=-h_e I_3\)、\(\Delta h_e=-3h_e\) 的直接后果。Hessian 对角每边六项，非对角每个同面配对至多 β。由块行和和 \(h_e^2+|\nabla h_e|^2\le4\beta^2w_e^2\)，右侧至多 \(4B_I^2\sum w_e^2\)。再用 \(E|g-H|^2=v_f/2,\ E|D|^2=2v_f\)，得到 (1)。一般平方可积源按截断的差使用同一界，逐边二范数闭合。此处对任一有限组求和，再对有限权取上确界。不要求把无限多个 Haar 变量同时拿来分部积分。

## 2　辅助高斯墙

另取相邻两片 X、Y，独立标准四维噪声 \(\xi_e\)，\(G=\sqrt\beta(X+Y)+\xi\)，\(C f=E[f(X)|G]\)。用 [WALL](../return-current/WALL.md) 的实际输入，给定 G 后 X、Y 独立同律，\(C^*C=P\)。记 \(J_F(f)\) 为固定 X、Y 和 F 以外的全部噪声后 \(C f\) 的平均条件方差，\(d_f=\langle f,\delta f\rangle\)。则
\[
 \boxed{\quad
 b_e=E|\partial_{G_e} C f|^2,\qquad
 \left(\sum_e b_e^2\right)^{1/2}\le\sqrt{\beta}\,d_f .\quad}          \tag{2}
\]
有限个 G 坐标条件微分的有界均值偏移使积分合法。给定其他 G 后再微分本组，由同一后验分解，
\[
 \partial_{G_e}Cf
  =\tfrac{\sqrt\beta}{2}E[(f(X)-f(Y))(X_e-Y_e)\mid G].
\]
令 \(D=f(X)-f(Y), H=(f(X)+f(Y))/2\)。将上式乘以 \(w_e\partial_{G_e}\overline{Cf}\)，**给定 X、Y** 在原独立噪声上分部积分，得
\[
 \sum w_e b_e
 =\tfrac{\sqrt\beta}{2}E[(\overline{Cf}-\bar H)D
                          \sum w_e(X_e-Y_e)\cdot\xi_e].
\]
最后的和给定 X、Y 后均值零，二矩至多 \(4\sum w_e^2\)。两因子的平方均值分别是 \(d_f/2\) 和 \(2d_f\)，Cauchy 后得到 (2)。换臂不改变 G。把两份独立高斯用在原交叉的两个因子上会破坏此等式。高斯 Poincaré 因而给 \(J_F\le\sum_{e\in F} J_e\le\sqrt{\beta |F|}\,d_f\)。另有 \(J_F\le\langle f,P\delta f\rangle\)，因为只给定 X 后的条件均值是 \(P f\)。后一界只给整块一次。

## 3　响应矩阵和活跃边

对原局部多项式 \(h_i\)，记 \(G_i\) 为 [一步回拉](../return-current/LOCAL.md)，\(D_i=G_i-h_i(X_1)\)。所有列要在一个释放集内。对任意系数 w 先合成 h，再用
\[
 I_g(w)=E|G_h|^2-2\|h\|^2+\|Ph\|^2,\quad
 I_D(w)=E|G_h|^2-\|h\|^2.
\]
差是给定过去到中央的未投影成本。全外部只用 \(I_D\)，过去及中央补集可用 \(I_g\)。相邻时间成本是 \(-\langle h,(P^{-1}-P)h\rangle\)，因只有前词中的负号未来项碰到下一片。非邻时间成本为零。时间消元仅在释放全部中心支架的时空管内成立。逐层总和保留同一 u，不能把每层最小特征方向分别归一再相加。

在辅助墙上，噪声分量命中 I 中每条边一次，单边和计 \(|I|\)，整块只计一。不同边选 r 条时单个基本面的平方系数为 \(\binom4r4^{r-1}\beta^{2-r}\)，r 为 2、3、4 时是 \(24,64/\beta,64/\beta^2\)。除 r 得 \(12,64/(3\beta),16/\beta^2\)。同边二阶仍按一条计，不能除二。[check_wall.py](check_wall.py) 用四元数基直接枚举并检查 [原式 (4)](../return-current/WALL.md) 的 92、104 两种费用及有重叠命中的例子。两种模型的费用分别用于 [增长带](WIDTH.md) 和 [标签](LABEL.md)。
