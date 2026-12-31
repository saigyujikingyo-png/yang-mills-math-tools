# 增长原盒的加强界

沿用 [Regulator](Regulator.md) 的原场、记录和符号。本节在相同全盒换元上改变内部生成树。附带的高斯比较矩阵按新树计算。主要加强来自二次项的一次额外分部和同色共轭的二次变分。本文只比较真实周期原场在有限格中的读数。

## 1　尺度

设 \(R\) 是充分大的二幂，\(4(b+3)\le R,\ N_{\min}\ge32R,\ R^5\le\beta\)。按下节取生成树。则
\[
 \boxed{\quad I(U_B;\mathcal E)+D(Eq_o\Vert\phi_M)
   = E D(q_o\Vert\phi_M)\le\tfrac12 E\mathcal F_M(q_o)
   \le C b^4(R^{-4}+R/\beta).\quad}                                \tag{S1}
\]
普通欧氏相对 Fisher 也受同阶控制。群参考见第 7 节。对距盒至少 \(D\) 的记录，在
\(\min(D,N_{\min},\beta^{1/5})\ge C_0(b+3)\) 时按 G1 同样选 \(R\)，其中 \(\beta^{1/6}\) 改成 \(\beta^{1/5}\)。于是
\[
          I(U_B;\mathcal E)\le C b^4(D^{-4}+N_{\min}^{-4}+\beta^{-4/5}).
\]
这允许 \(b=o(\min(D,N_{\min},\beta^{1/5}))\)。取 \(b=\lfloor\beta^\epsilon\rfloor\)，若 \(D,N_{\min}\gtrsim\beta^{1/5}\)，任一固定 \(\epsilon<1/5\) 均给趋零。坐标序树的高斯模型仍可用 G1，不能把本节的 \(M\) 换回该模型的 \(M\)。

## 2　盒内二幂树

临时把 \(B\) 的左下角当网格坐标零，各轴顶点为 \(0,\ldots,2b\)。初步长取严格大于 \(2b\) 的最小二幂，初树只有一个顶点。由步长 \(2h\) 细分至 \(h\)，先将原树各边沿直线平分，保留两半。对于其余新格点 \(x\)，取 \(x/h\) 的首个奇坐标，沿该轴减 \(h\) 连一边。奇坐标数严格下降，故仍是树。一个已在旧边中点的点只有一个奇坐标，它朝较小坐标的半边也已存在。因此从任意细点到把各坐标向下舍入为 \(2h\) 倍数的顶点，树包含依轴序向下的直段路。以此递推，从格点 \(x\) 到其步长 \(s\) 下舍点，树内路在每个二幂步长至多四段，段长等于该步长。截短的末胞同样成立。建成后仍以原盒中心为根。

对每条盒内边 \(e=(x,y)\)，令 \(h_e\) 是两端下舍点首次相同的最小二幂步长。对面 \(f\) 令 \(h_f\) 为其各边的最大 \(h_e\)。同层不一致要求变动坐标跨越分界，故
\[
 \#\{e:h_e>s\}\le C b^4/s,\quad
 \sum_e h_e\le Cb^4\log(2b),\quad
           \sum_e h_e^a+\sum_{f\subset B}h_f^a\le C_a b^{3+a}
                                               \quad(a>1).          \tag{S2}
\]
从任一顶点到根的树路是两条向下路消去公共末段，每条基本圈去掉共同起止段后只需用到 \(h_e\) 及以下的步长。对任一如此得到的路，在格林内积二范中按直段相加，每段付 \(C\sqrt{\text{长}}\)。各档为几何和。因此
\[
 M_{ll}\le C h_l,\quad
 \langle P_x,GP_x\rangle\le C b,\quad
 \langle P_x-P_y,G(P_x-P_y)\rangle\le C h_e.                        \tag{S3}
\]
G2 的下界和 G3 的最小填面不变。这里 \(P_x\) 表由根到 \(x\) 的树路流。

记 \(T^0\) 为原坐标树，\(T\) 为新树，盒外取 \(T=T^0\)。外部只作微分框架，无需使外部路与内部新树拼成树。每条路都是简单路，G7 的 \(\operatorname{div}_e t_x=0\) 继续成立。内盒树规键满足
\[
      \|1-V_e\|_q\le C_q\sqrt{h_e/\beta},\qquad
      \|T_x-T_x^0\|_q\le C_q\sqrt{b/\beta}.                        \tag{S4}
\]
证明时把一条逐层向下路从细到粗化成同端点的坐标路。加入步长 \(h\) 的至多四段时，已化简部分的每个坐标位移至多 \(h\)。重新按轴排序只需常数只最长边 \(\le Ch\) 的矩形。各档 \(C_q\sqrt{h/\beta}\) 相加为最大档的常数倍。两条向下路合并后再作有限次换序。边圈用共同下舍点，头尾共轭不改弦距。树路用两端首次共同祖点或最终下舍点。所有交换均留在原盒内。对这里的单位圈主对数，割点尾界也可只取任意固定高阶矩，不需要全阶常数。具体在第 6 节给出。

## 3　辅助框架的局部导数

沿用 G6 的 \(H_x\)，其粗点取 \(T^0\)。本节用
\(\delta=\sqrt{R/\beta}\)。G6–7 中原来的 \(\log^2(2R)\) 可以删除。每条平均路由初层有限段和步长几何递减的各至多四段组成。任一前缀从其最细的末段向前化成有序坐标路，处理一档时已合并的尾部在每个方向位移至多该档步长的常数倍。与 S4 同理，每档只需常数只该尺度矩形。故每一前缀与 \(T^0\) 同端点路的差为 \(O_{L^q}(\delta)\)，G6–7 的证明照用。与 \(T\) 比较时再用 S4。高阶例外估计仍成立，因为 \(R^5\le\beta\)。记 \(A'_e,F'_f\) 如 G10。

梯度范数取全部原边的平方和开根。每条直段长 \(h\)，其有序积的微分 Hilbert–Schmidt 范数至多 \(C\sqrt h\)，因为每根原边只出现一次。按档相加给
\[
 |\nabla T_x|+|\nabla T_x^0|+|\nabla H_x|+|\nabla\Theta_x|
       \le C\sqrt R,\qquad
                  \|\nabla A'_e\|_{L^2}\le C\sqrt\beta.            \tag{S5}
\]
第二式需额外证明。设 \(D_h\) 为步长 \(h\) 邻点的 \(\|\nabla(\Theta_xP_{xy}-\Theta_y)\|_2\) 的最大值，此处 \(P_{xy}\) 表直路积。G6 的插值比较按乘积求导。每个待换序的短路差的导数至多 \(C\sqrt h\)，因为总共只有常数段。若导数落在共同的父角值，其费用至多 \(C\sqrt R\sqrt{h/\beta}\) 由前一式和换序的二范。父角对的项用
\[
 \Theta_i P_{iy}-\Theta_j P_{jy}
 =(\Theta_i P_{ij}-\Theta_j)P_{jy}
     +\Theta_i(P_{iy}-P_{ij}P_{jy}).
\]
首项对括号求导的系数合计 \(1/2\)，对末路求导只付 \(C\sqrt h\)。故 \(D_{h/2}\le D_h/2+C\sqrt h,\ D_{4R}\le C\sqrt R\)，从而 \(D_1\le C\)。将 \(\eta\) 用于邻点差时，额外导数由 \(\|D^2\eta\|_\infty C\sqrt R\|\Theta_x U_e-\Theta_y\|_2\le C\sqrt{R/\beta}\) 支付。最后用
\(A'_e/\sqrt\beta=\Im((H_xU_e-H_y)\overline H_y)\) 即得 S5。

因此 G8 对 \(\|u\|_{\ell^2}\le C,\ \|u\|_{\ell^1}\le CR\) 的权加强为
\[
 \|\sqrt\beta(Z_H-Z_T)S\|_2
       \le C(\delta+\sqrt{R/\beta}+R^2\delta/\sqrt\beta)
       \le C\sqrt{R/\beta}.                                        \tag{S6}
\]
同样可取 \(T^0\)。G7 中的散度以 \(T^0\) 为参照证明，界为 \(CR\delta\)。此处使用 \(R^5\le\beta\)。

## 4　对二次项再分部一次

固定 \(p\subset B\)，取 G9 的 \(u_p\)，记作 \(u\)。取正面 \(f=(x;\mu,\nu)\)，按 \(\mu,\nu,-\mu,-\nu\) 有序读。令 \(e_\mu,e_\nu\) 从 \(x\) 出发，\(e'_\nu,e'_\mu\) 分别是对边，均为正向。对 \(Z_H(u,E)\) 微分面作用，在四角 \(H\) 皆单位时精确有
\[
 \begin{split}
 \sqrt\beta Z_H S_f
  = F'_f\cdot\{(du)_f E
   + u(e'_\nu)(\operatorname{Ad}_{V'_{e_\mu}}-I)E
   - u(e'_\mu)(\operatorname{Ad}_{V'_{e_\nu}}-I)E\},\qquad
 V'_{xy}=H_x U_{xy}\overline H_y .
 \end{split}                                                       \tag{S7}
\]
逆第三步的插入前缀是整圈乘 \(V'_{e_\nu}\)，逆末步是整圈，整圈共轭保持自己的虚部。由四元数恒等式
\((\operatorname{Ad}_v-I)E=2\Im v\times E+O(|1-v|^2)\)，误差的二范合计 \(O(R/\beta)\)，个别非单位例外由 G6 的任意高阶稀有界支付。故除 \((F')^E(du)\) 外，剩下常数份 \(2/\sqrt\beta\) 倍的
\[
     L=\sum_f a_f F'_f\cdot(A'_{e(f)}\times E),\qquad
 |a_f|\le C(1+|x_f-x_p|)^{-3},\quad \sum|a_f|\le CR .             \tag{S8}
\]
每份 \(e(f)\) 是一条相邻边，\(a_f\) 为确定权且只在 \(|x_f|_\infty\le2R+4\) 非零。下证 \(\|L\|_2\le C\sqrt{\log(2R)}\)。

### 4.1　把其中一份面变量换成作用导数

对 S8 的每张 \(f\) 再取 G9 的构造 \(\widetilde u_f\)，切函数改为在半径 \(9R/4\) 内恒一，半径 \(11R/4\) 外恒零。故全部二次展开仍留在 \([-3R,3R]^4\)，所有源到新切换带的距离 \(\ge cR\)。记三分量
\[
          s_{f,j}=\sqrt\beta\, Z_{T^0}(\widetilde u_f,E_j)S.
\]
直接用 G10–11 的粗估计，到 \(F'_f\) 为止，得
\[
 \|s_f-F'_f\|_2\le C(R^{-2}+R/\sqrt\beta)\le C R^{-3/2},
               \qquad \|s_f-F'_f\|_4\le C R .                      \tag{S9}
\]
为明确这里没有循环，S6 先换至 \(H\)，S7 不作二次展开，仅用 \(\|1-V'_e\|_4\le C/\sqrt\beta\) 支付 \(CR/\sqrt\beta\)。然后 G10 把 \(F'(d\widetilde u_f)\) 换成 \(dA'(d\widetilde u_f)\)，付 \(C\log(2R)/\sqrt\beta\)。G9、G4 和 \(F'-F^0=O_{L^2}(\delta)\) 处理边界，源处 G10 换回 \(F'_f\)。这里 G4 使用原坐标树 \(T^0\)。四范直接沿 \(s_f\) 每根边用六张面及 \(\ell^1\) 权和。插值到 \(20/9\) 范，二范权 \(4/5\)，四范权 \(1/5\)，得 \(C/R\)。因 \(\|A'_e\|_{20}\le C\)，在 S8 换为 \(s_f\) 的总二范费用至多 \(C\)。

### 4.2　随机向量场和散度的抵消

令 \(D_f=A'_{e(f)}\times E\)。对每条正边 \(g=(z,z')\) 定义左乘场
\[
 Y_g^*=\sum_f a_f\widetilde u_f(g)\operatorname{Ad}_{(T^0_z)^{-1}}D_f .
\]
则 \(\sum_f a_f s_f\cdot D_f=\sqrt\beta\,Y^*S\)。S5 和四维卷积给
\[
 \|Y_g^*\|_2+\beta^{-1/2}\|\nabla Y_g^*\|_2
 \le C\sum_f(1+|x_f-x_p|)^{-3}(1+|z-x_f|)^{-3}
 \le C(1+|z-x_p|)^{-2}.                                           \tag{S10}
\]
末式分两端距离的一半内和其余二幂壳求和。对 \(g\) 平方求和只付 \(C\log(2R)\)。

散度由 \(\operatorname{div}Z_{T^0}=0\) 得
\[
        \operatorname{div}Y^*
        =\sum_{f,j}a_f Z_{T^0}(\widetilde u_f,E_j)(D_f)_j .
\]
对 \(Z=Z_{T^0}(\widetilde u_f,E_j)\) 和任意所需的 \(e=(x,y)\)，有确定实数 \(\lambda_{f,e}\) 使
\[
       \|\beta^{-1/2} Z A'_e-\lambda_{f,e}E_j\|_2\le C R\delta .
                                                                    \tag{S11}
\]
确实，微分 \(\Theta_x\) 的任一有序路积，插入的颜色是
\(\pm\widetilde u_f(g)\operatorname{Ad}_{P(T_z^0)^{-1}} E_j\)，其中 \(P\) 是到 \(z\) 的相应前缀。以第 3 节前缀界把共轭换为恒等并把末路积换成 \(T_x^0\)，每次二范损失 \(C\delta\)，因为 \(\sup|\widetilde u_f|\le C\)。次数至多 \(CR\)。余下的主项 \(q_x E_j T_x^0\) 的 \(q_x\) 为各路有向权和的平均，\(|q_x|\le CR\)。通过 \(\eta\) 时，将其微分移到 \(T_x^0\)，在切向恒等，费用仍为 \(CR\delta\)。对 \(H_x U_e\bar H_y\) 用乘法法则，把未微分的 \(H\) 换为 \(T^0\)，把 \(T_x^0 U_e (T_y^0)^{-1}\) 换为一，损失同阶。即得 S11，\(\lambda_{f,e}=q_x+\widetilde u_f(e)-q_y\)。由于 \((E_j\times E)_j=0\)，散度中的主项逐项为零。故
\[
       \beta^{-1/2}\|\operatorname{div}Y^*\|_2\le C R^2\delta\le C .
\]
G8 证明中的两次分部恒等式用于 \(Y^*\)，结合 S10 得
\(\|\sqrt\beta\,Y^*S\|_2\le C\sqrt{\log(2R)}\)，证毕 S8 所需估计。

### 4.3　回到单面和原树

由 S6–8，
\(\|\sqrt\beta Z_T(u_p,E) S-(F')^E(du_p)\|_2\le C\sqrt{R/\beta}\)。
按 S9 相同的 G9–10 换元和 G4 边界，得到对每个内盒源
\[
       \|\sqrt\beta Z_T(u_p,E) S-(dA)_p^E\|_2
       \le C\left(R^{-2}+\sqrt{R/\beta}+h_p/\sqrt\beta\right).       \tag{S12}
\]
末项只来自在源处换回新树的 \(F^T\) 与 \(dA\)，其中 \(A_e=\sqrt\beta\Im V_e\)，S4 给二阶余项 \(C h_p/\sqrt\beta\)。S4、G6 给 \(F^T-F'=O_{L^2}(\delta)\)。于是 G3、S2 给
\[
 E|M^{-1/2}r|^2\le C\{b^4(R^{-4}+R/\beta)+b^5/\beta\},
                                                                    \tag{S13}
\]
\(r\) 与 G12 相同，所用的基本圈现在属于新树。

## 5　消除树路共用的长前缀

对 G13 的末项，若直接用 G14，按 S2 会多一个 \(\log(2b)\)。下面给无此因子的估计。令
\[
  v_x=M^{-1/2}J^t GP_x
\]
只用无颜色矩阵。G2 和 S3 给 \(\|v_x\|^2\le C b,\ \|v_x-v_y\|^2\le C h_e\)。固定一个分量 \(i\) 和一种颜色 \(E\)，记 \(b_x=(v_x)_i\)。给全部非弦原边，在弦变量上考虑流
\[
          W_l(t)=e^{t b_{y_l}E}\,W_l\,e^{-t b_{y_l}E}.
\]
记微分为 \(Q_i\)。该流保乘积 Haar，\(Q_i\) 对真实作用的分部给
\[
                     E|\sqrt\beta\, Q_i S|^2=E Q_i^2 S .            \tag{S14}
\]
同样可在给所有非弦原边后证明。G13 的末项左乘 \(M^{-1/2}\) 后的相应分量正是 \(-\sqrt\beta Q_iS\) 对 \((W,\mathcal E)\) 的条件投影。故只需估计 S14 在 \(i\) 上的和。

对 \(f\subset B\) 在树规中读其四个因子 \(V_e^{\pm1}\)。树边为一，也可同样共轭。由于每个因子用**同一种颜色**，所有 \(b_{y_e}\) 同时减去面内同一 \(b_z\)，乘积实部对任意 \(t\) 都不变。写 \(d_e=b_{y_e}-b_z\)。把各因子写为 \(1+(V_e^{\pm1}-1)\) 后，空项和单因子实部皆为常数，余项含至少两个弦差。对每项求两次导，得
\[
           |Q_i^2 S_f|\le C\sum_{e\in\partial f} d_e^2
                                    \sum_{e\in\partial f}|1-V_e|^2 .
\]
先在 \(i\) 上相加，前和由 S3 至多 \(Ch_f\)，再对后一和取期望由 S4 至多 \(C h_f/\beta\)。这给内面总费用 \(C b^5/\beta\)。

余下含弦的面仅 \(O(b^3)\) 张。此处不减共同量，把不在盒内的边的转速设为零。对外顶点在当前场值冻结 \(T^0\)，对内顶点冻结 \(T\)，再读面因子。沿给定弦流此表示恒等，因为内树不读任何弦，外框架只作固定换基。每个面因子至一的平方均值至多 \(C b/\beta\) 由 S4 及坐标树矩给出，包括越界边。转速平方对 \(i\) 求和至多 \(Cb\)，边界总费用同样 \(C b^5/\beta\)。因此
\[
     E\left|M^{-1/2}\sum_l C_{\cdot l}\otimes
            (I-\operatorname{Ad}_{W_l})^t s_l\right|^2\le C b^5/\beta .
                                                                    \tag{S15}
\]
没有在逐边确定的角度下断言各个面项的二阶导数非负。

## 6　主图和熵

沿用 [Regulator §6](Regulator.md) 的主图计算。对每根弦由 S4 及角弦比较有 \(E|X_l|^q\le C_q h_l^{q/2}\)。在单弦 \(\theta\ge\pi/2\) 的区域，半径 \(1/\beta\) 球积分法给无条件 Haar 密度上端
\(C_q\beta^3(h_l/\beta)^{q/2}\)。因 \(h_l\le Cb\le C\beta^{1/5}\)，这可以小于任意预定负幂乘固定常数。故割点处依旧有 \(E|\nabla_{x_l}\log j|^2\le C h_l/\beta^2,\ E|\log j|\le C h_l/\beta\)。G14 对 \(P-I\) 仍适用，得到
\[
 E|M^{1/2}(\nabla\log q_o-s)|^2\le C\sum_l h_l^2/\beta\le C b^5/\beta ,
 \qquad
 E|M^{-1/2}(X-Y)|^2\le C\sum_l h_l^3/\beta^2\le C b^6/\beta^2 .
\]
S13、S15 和 G13 因此给 S1 的 Fisher 上端。树独立性、主图延零和熵链式法则保持。\(b^5/\beta\le b^4 R/\beta\)，合并即 S1。

## 7　群参考

记 \(\mathfrak s=b^4(R^{-4}+R/\beta)\)，用新树矩阵取 G16 的群参考，有
\[
              E D(p_o\Vert k_{\beta,M})\le C\mathfrak s .           \tag{S16}
\]
G16 的归一化证明中 \(\sum_l E|\mathsf Y_l|^4\le C\sum_l h_l^2\le C b^5\)，故 \(|\log Z_*|\le C b^5/\beta\)。同样 \(E\beta\sum_l(1-\Re W_l)^2\le C b^5/\beta\)。由 S1，
\(E|M^{-1/2}X|^2\le4E D(q_o\Vert\phi_M)+6k\log 2\le C b^4\)，在高斯上对 \(e^{|M^{-1/2}X|^2/4}\) 用熵不等式即得。于是交叉项由第 6 节至多 \(C b^5/\beta\)。雅可比项支付 \(C\sum h_l/\beta\)，证得 S16。

如需显式双向粗界，可取
\[
 E\left[D(p_o\Vert k_{\beta,M})+D(k_{\beta,M}\Vert p_o)\right]
 \le C\,b^4\log(2b)\,\mathfrak s(1+\log_+(1/\mathfrak s)).          \tag{S17}
\]
S4 可以取 \(C_q=C\sqrt q\)。对单只矩形由 [Poisson CP1](../physical-tube288/Poisson.md) 的二倍整数阶矩和 P8 得 \(\sqrt q\)，再按几何档三角。令 \(B_*=b^4\log(2b)\)。因 \(\sum h_l\le C B_*\)，Jensen 给 \(E\exp(c\sum |X_l|^2/B_*)\le C\)，给记录后的二阶矩也有同一界。S3 给 \(\operatorname{Tr}M\le C B_*\)，\(|\log\det M|\le C B_*\)。所以 G16 的对数差截断证明中，所有 \(b^5\) 的矩尺度均可换为 \(B_*\)，其中参考归一化比已由 S16 之前的估计控制。S17 没有给 S1 同样的逆向趋零窗。S16–17 追加独立树运输后对原盒和任意可测读数也成立。

