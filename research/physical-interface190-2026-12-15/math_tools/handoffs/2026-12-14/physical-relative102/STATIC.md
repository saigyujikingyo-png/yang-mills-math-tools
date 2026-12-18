# 真空静荷能量的固定格距首项

此页独立于相对场的低频与符号估计。用 [CHARGE](CHARGE.md) 的记号。
在固定空间周期格，普通首根为 \(\lambda\)，基本与反基本两静荷首根为
\(\lambda_c(x,y)\)。取格步能量
\(V_\beta(x,y)=-\log(\lambda_c(x,y)/\lambda)\)。
只要求 \(\beta\to\infty\) 和空间三周期都趋无穷，不限相对速度。则
\[
 \boxed{\quad
 \beta V_\beta(x,y)\longrightarrow 3[g_3-g(z)]
              \qquad(z=y-x\ \text{为固定格点位移}).\quad}            \tag{29}
\]
特别地，最近邻为 \(1/2\)。若空间格距趋无穷，则
\(\liminf\beta V_\beta(x,y)\ge 3g_3\)。
本页首根在每只有限空间盒先取无限时间，随后才取大 \(\beta\) 和空间极限。

## 1　真核和全圆

在矩阵值函数上用 \(F(X^h)=h_x F(X)h_y^{-1}\) 的正交投影。
它与磁半权、正中心电卷积对易，见 [第 99 轮 FRAME §1](../physical-holonomy99/FRAME.md)。
在卷积积分中作 \(Y\mapsto Y^q\)，所得核正是
\(T_c(X,Y)=T(X,Y)M(X,Y)\)。这里 \(M\) 作用为 \(F\mapsto E_*q_x F q_y^{-1}\)。
两转移均为紧正半定算子，首根为正。后者也可由任一非零路径协变量及
基本 Wilson 权的各 Peter–Weyl 系数严格正得到。
长度 \(n\ge3\) 的周期时间给
\[
   \frac{\operatorname{Tr}T_c^n}{\operatorname{Tr}T^n}
      =E_{\rm W}\operatorname{Tr}(M_0\cdots M_{n-1})
      \le 4E_{\rm W}\prod_{j<n}\|M_j\|_{\rm op}.                   \tag{30}
\]
先在逐缝估计中保留误差的联合指数矩，才能在这里取 \(n\to\infty\)。

## 2　条件分部积分给下端

取含 \(x,y\) 的固定大小整数盒 \(D\)，或当两点远离时取两只互不相邻的固定盒并。
\(H_D\) 是零外延的三维自由正 Laplace 算子，\(G_D=H_D^{-1}\)。
每个分量内用空间 \(X\) 的短树路选标架，记从根到点的伴随坐标变换为 \(O_u\)。
对支撑于 \(D\) 的实三向量表 \(h\)，取 \(f_u=O_u h_u\)。
由有限盒内每个树闭路都能由固定个数的面填入，
\[
 \max_{\{u,v\}\subset D,\ u\sim v}
      |O_u^{-1}R(X_e)O_v-I|\le C_D
                 \left(\sum_{p\subset D}|X_p-1|^2\right)^{1/2}.
\]
记 \(\omega=\sum_{p\subset D}|X_p-1|^2+
                 \sum_{e:e\cap D\ne\varnothing}E_*|P_e-1|^2\)。
对缝作用 \(S\)，设 \(Y_h=\epsilon^{-1}S'_f\) 为标量得分。
按 [GREEN §2](GREEN.md) 的二阶导数和单份分部积分，
\[
 E_*Y_h=0,\qquad E_*Y_h^2=E_*S''_f
        \le(1+C_D\sqrt\omega)\langle h,H_D h\rangle .              \tag{31}
\]
实部用 \(\operatorname{Re} P_e\le1\)，叉积项用
\(E_*|a_e|\le(E_*|P_e-1|^2)^{1/2}\)，再用有限盒 Poincaré。
盒外零值边已经计入 \(H_D\)。

给单位向量 \(u\in\mathbb C^4\)，写 \(w=Mu\)。
沿 \(f\) 微分 \(\mathcal U(q)u\)，得
\[
 E_*[Y_h(\mathcal U(q)u-w)]=
 \epsilon\big[t(f_x)\otimes I+I\otimes\overline{t(f_y)}\big]w ,
 \qquad t(v)=\sum_{a=1}^3 v_a t_a .
\]
此处 \(t\) 表基本表示的李代数线性映射。取 \(H_D\otimes I_3\) 下正交归一的全基 \(h\)，
(31) 给得分 Gram 矩阵上端。故上式右侧的平方和至多
\((1+C_D\sqrt\omega)(1-|w|^2)\)，这是对各输出坐标分别用 Bessel 不等式。
左、右两端的对角贡献合为
\(3\epsilon^2(G_D(x,x)+G_D(y,y))|w|^2\)。
交叉贡献下端为 \(-6\epsilon^2G_D(x,y)|w|^2\)，
因 \(G_D(x,y)\ge0\)，两个颜色标架正交且每个单位方向的 \(t\) 酉。
令
\[
 c_D=3\langle\delta_x-\delta_y,G_D(\delta_x-\delta_y)\rangle .
\]
得逐场上端
\[
 \|M\|_{\rm op}^2\le\left(1+\frac{c_D}{\beta(1+C_D\sqrt\omega)}\right)^{-1},
 \qquad
 \log\|M\|_{\rm op}\le-\frac{c_D}{2\beta}
                        +C_D(\beta^{-1}\sqrt\omega+\beta^{-2}).      \tag{32}
\]

把 (32) 用在 (30)。给所有空间片时电面各层条件期望正是式中的 \(E_*\)。
按 Jensen 及 [原面联合指数矩](../../2026-12-12/variance69/TRANSFER.md)，
某固定 \(a_0>0\) 有
\(E\exp(a_0\beta\sum_{j<n}\omega_j)\le e^{C_D n}\)。
用 \(\sqrt\omega\le\beta^{-1/2}(1+\beta\omega)\) 和小于一的幂次 Jensen，
误差指数积分至多 \(e^{C'_D n\beta^{-3/2}}\)。固定盒取 \(n\to\infty\)，得
\[
 V_\beta(x,y)\ge \frac{c_D}{2\beta}-C'_D\beta^{-3/2}.               \tag{33}
\]
固定格距先取 \(\beta\to\infty\)，再放大 \(D\)，零外延格林核按路径单调趋于自由核。
格距发散时保持两盒分离，最后各自放大，保留两项对角自能。

## 3　有限电流试函数给上端

固定不同顶点 \(x,y\) 的整数格位移。取任意有限支撑实电流 \(j\)，
\(d^*j=\delta_x-\delta_y\)，其中 \(d f(uv)=f_u-f_v\)。
可写 \(j=\sum_\gamma a_\gamma j_\gamma\)，每条 \(\gamma\) 为从 \(x\) 到 \(y\)
的有限路，\(j_\gamma\) 计有符号经过次数，\(\sum a_\gamma=1\)。
确实减去一条固定路后，剩余有限散度零流可逐圈消去，
每圈沿去回同路接到 \(x\)，再续走固定路并减去固定路。
用 \(F(X)=\sum_\gamma a_\gamma X_\gamma\) 乘普通单位首向量作试函数。
矩阵范数取半迹归一的 HS，由普通真空一步边缘，
\[
 1-\lambda_c/\lambda
   \le\frac{E_{\rm vac}|F(X)-q_x F(Y)q_y^{-1}|^2}
                 {2E_{\rm vac}|F(X)|^2}.                           \tag{34}
\]
分母趋 2，因固定同端点各路的差在 \(L^2\) 趋零。
将分子中的路径差乘固定回路运输以回到 \(x\)，除以 \(\epsilon\)。
沿路展开 \(q_uY_eq_v^{-1}=P_e X_e\)，与 [BLOCK §1](BLOCK.md) 相同。
一次项是按 \(j_e\) 加权、搬到 \(x\) 的电面虚部除以 \(\epsilon\)，
总符号不影响平方。换用各边预定根路只造成 \(o_{L^2}(1)\)，
因多个固定根路相差固定闭路，乘缩放面后仍由真面四矩控制。
按 [第 69 轮 CASIMIR §1](../../2026-12-12/variance69/CASIMIR.md)，
每色的极限协方差是四维二形式正交投影的电面压缩 \(P_{\rm el}\)，
故 \(\limsup\beta V_\beta\le(3/2)\langle j,P_{\rm el}j\rangle
\le(3/2)\sum_e j_e^2\)。这里用固定路已得 \(1-\lambda_c/\lambda=O(1/\beta)\)。

有限支撑流的能量下确界为 \(2(g_3-g(z))\)。
具体地，将一条路径流正交投影到所有有限闭路流张成空间的正交补。
所得流与全部单位面环流正交，故无旋，且散度仍为 \(\delta_x-\delta_y\)。
Fourier 上除原点外，无旋流只能沿梯度方向，散度唯一确定它。
Parseval 给平方范数
\(\int |1-e^{ik\cdot z}|^2/[2\sum_i(1-\cos k_i)]\,dk/(2\pi)^3\)。
用有限个闭路逼近投影即可。结合 (33) 得 (29)。
\(x=y\) 时单位矩阵方向已经给普通首根。

## 4　量词

(29) 是格步裸静荷能量的首项。两点距离发散时这里没有相配的上端。
证明没有沿增长路径直接套固定模板极限。物理长度固定、去自能后的静态势、
真空中性热谱三者都还需要不同输入。
