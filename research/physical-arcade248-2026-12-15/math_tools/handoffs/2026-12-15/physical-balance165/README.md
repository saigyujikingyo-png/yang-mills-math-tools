# 第 165 轮　平坦区的一形式、逐边力与有序括号的领先抵消

2026-12-17，式号 BA。接 [WF4、6、21–24](../physical-forms162/README.md)、[SV16–21](../physical-survival164/README.md)、[MC30–31](../physical-curvature163/README.md) 和[轨道公式 (36)](../../2026-12-14/physical-holonomy99/ORBIT.md)。本文只用原四维基本表示 \(SU(2)\) Wilson 概率。结论以 §1 的一形式为输入，截断和维数提取在外部做。

* **可直接替换 WF22 的常数。** 四个方向统一取正正有向面和它的左下起点。单位一形式的有序括号负贡献乘 \(\beta\) 后至少为 \(32g_4+2+\|\sum_i b_i\|^2-o(1)\)。四角平均至少为 \(32g_4+3-o(1)\)。这里 \(g_4\simeq0.15493339\)。把一个面的起点改变会连同 \(C_p\) 一起改变这笔数。
* **可以消去括号。** 在上述费用有界时，令 \(H=\nabla b\)，\(\mathcal C^\circ\) 为 BA5 中不带起点项的旋度。原式变成
  \[
       \beta\|D b\|^2=2+\|H\|^2+2\beta\|\mathcal C^\circ\|^2+o(1).
  \]
  三份量各自的下端为 \(40g_4,\ 24g_4,\ 8g_4\)，已把 Ricci 的二计入中项。首项下端约为 \(6.19734\)。只用点规等变、带权 Hodge 费用、水平残差和小面支撑。无需普通概率换元或先把原场换成高斯场。
* **剩下的必要条件。** 逐边力通过有限路的显式算子给出上述三份常数。扣除它们后，两份非负平方 \(h,c\) 分别量度 Hessian 和旋度的剩余量。括号剩余量为 \(h+c\)，空间导数剩余量为 \(h+2c\)。这些剩余场沿任一固定格步的协变差趋零。所有固定偏移上的 Hessian 块已经确定。即使恰好饱和，也必须存在长程的异边 Hessian。BA33 另给逐行的显式对数下端。
* **梯度选根后的实际分布。** 在 BA35 的幂次、上确界和原胞压强输入下，BA36、39 给出全部三色面波动与一阶空间差的联合极限。面波动是 Maxwell 高斯场的旋度。空间差还允许一个与高斯场独立的、在任意固定窗口内相同的无迹随机矩阵。
* **三色不能过快退成两色。** 按 \(|b(x)|^2\) 抽根，令 \(v=b(x)/|b(x)|\) 为四行三列实矩阵。只要求 BA4 和 \(\|\nabla b\|=O(1)\)，最小奇异值乘 \(\sqrt\beta\) 依概率趋向无穷。加上 SU3 可给的宽松速率，BA50 把尺度提高到 \(\sqrt{\log\beta/\beta}\)，并给出小球概率。其中允许逐场选择最弱的颜色方向。四条轴的任一预定单位线性组合也有同尺度的下端。**§9.5 用第二档小作用窗去掉了 \(\|\nabla b\|\) 上界**，适用于整批截后方向。

## 1　有限原格与结论

四维各周期同为 \(L\to\infty\)，\(\beta\to\infty\)。每正边一只单位三球，速度为 \(\dot U_e=b_eU_e\)，\([z,w]=2z\times w\)。取
\[
 \begin{split}
 P_{ij}(x)&=U_i(x)U_j(x+i)U_i(x+j)^{-1}U_j(x)^{-1}
            =c_{ij}(x)+F_{ij}(x),\qquad i<j,\\
 S&=\sum_{x,i<j}(1-c_{ij}),\qquad \rho=Z^{-1}e^{-\beta S}dU,\qquad
 Z_S=\nabla S,\quad B=\nabla^2 S,\\
 H_1&=\beta^{-1}(\nabla_\rho^*\nabla+2)+B,\qquad
 \beta\mathfrak h(b)=\|d_\rho^* b\|^2+\|db\|^2 .
 \end{split}                                                     \tag{BA1}
\]
这里 \(dU\) 是积概率 Haar。\(d,\nabla\) 作用于配置流形。后面的 \(D\) 只作用于格点标号。无下标的范数含 \(\rho\) 积分和所有自由指标的平方和，矩阵取 Hilbert–Schmidt 范数。空间二形式只计 \(i<j\)。用 \(F_{ji}=-F_{ij}\) 延拓。记
\[
 T_i u(x)=\operatorname{Ad}_{U_i(x)}u(x+i),\quad D_i=T_i-1,\quad
 (\partial v)_{ij}=D_i v_j-D_j v_i,\quad
 \delta v=\sum_iD_i^*v_i,\quad A_U=\sum_i D_i^*D_i .
 \tag{BA2}
\]
各分量的空间坐标均在正边起点。\(A_U\) 逐分量作用。对任一面用 WF21 的 \(u_r\)，写
\[
 C=\sum_{r=1}^4 u_r,\quad J=\sum_{r<s}[u_r,u_s],\qquad
 \mathcal J(b)=-\beta E_\rho\sum_{x,i<j}\langle F_{ij},J_{ij}\rangle .
 \tag{BA3}
\]
取光滑实一形式，点规等变，即每个 \(b_i(x)\) 随起点的伴随作用变换。允许附带实列指标，各二次式按列相加。复数情形分实、虚两列。先取 \(\|b\|=1\)，并假定
\[
 \beta\mathfrak h(b)=o(1),\qquad
 \sqrt\beta\|\delta b\|=o(1),\qquad
 b_i(x)\ne0\ \Longrightarrow\
 \max_{|y-x|_\infty\le R,\,k<l}|1-P_{kl}(y)|\le\epsilon ,
 \quad R\to\infty,\quad \epsilon\to0 .                           \tag{BA4}
\]
若给的是面价上界 \(\eta\)，取 \(\epsilon=\sqrt{2\eta}\)。同一球内的条件只在非零分量附近要求。导数块以输出边为根也有此支撑性质，因严格违反条件是开事件。无需截断后仍是精确梯度。一形式乘以点规不变、依起点而变的标量仍然等变。

写 \(E_{ij}=D_i b_j\)，\(Y_{ij,l}=[F_{ij},b_l]\)，\(m=\|b\|^2\)，并令
\[
 \begin{split}
 \mathcal C^\circ_{ij}&=E_{ij}-E_{ji}-\tfrac12(Y_{ij,i}+Y_{ij,j}),\\
 A(b)&=\sum_{i<j}\|b_i+b_j\|^2=2m+\|\textstyle\sum_i b_i\|^2,\\
 g_4&=\int_{[-\pi,\pi]^4}\frac{dk/(2\pi)^4}{\sum_i(2-2\cos k_i)},\\
 q&=m+\|H\|^2+\beta\|C\|^2,\qquad H=\nabla b .
 \end{split}                                                     \tag{BA5}
\]
**定理。** 对 BA4 的单位形式，有不附加 \(q\) 上界的结论
\[
 \boxed{\begin{split}
 2+\|H\|^2&\ge24g_4-o(1),\\
 \mathcal J(b)&\ge32g_4+A(b)-o(1),\\
 \beta\|D b\|^2&\ge40g_4-o(1).
 \end{split}}                                                    \tag{BA6}
\]
为把有界和无界情形写在一起，以下 BA7–30 可先把单位形式除以原来的 \(\sqrt q\)，同名仍记 \(b\)。也可直接用满足 BA4、\(m+\|H\|^2+\beta\|C\|^2=O(1)\) 的任意形式，允许 \(m\to0\)。设
\[
  h=\|H\|^2-(24g_4-2)m,\qquad c=\beta\|C\|^2-8g_4m-A(b).
\]
则
\[
 \boxed{\begin{aligned}
 h&\ge-o(1),\qquad c=\beta\|\mathcal C^\circ\|^2-8g_4m+o(1)\ge-o(1),\\
 \mathcal J(b)&=32g_4m+A(b)+h+c+o(1),\\
 \beta\|D b\|^2&=40g_4m+h+2c+o(1).
 \end{aligned}}                                                  \tag{BA7}
\]
还原单位形式时 BA7 的误差为 \(o(q)\)。BA7 中 \(h,c,h+2c\) 分别是 BA22 的强平方。BA28 给出只用 \(F\) 与原逐边力的括号扣除式。这里 \(c\) 不带面下标，区别于半迹 \(c_{ij}\)。

物理应用保留[同史提取](../../2026-12-12/physical-rg83/INPUT.md)、[普通 S1 无界支](../physical-spectra116/RECORDS.md)、[CF2](../physical-clock160/README.md) 和 SV 的全部上游前提。\(u=2^nu_0\)，空间 \(u(4,8,32)\) 的完整 Gauss 热迹给 \(X=K_n(1)^2/K_n(2)\)，工作圆 \(La=16u\)，四向同长。固定有限物理前缀、几何、整数步逼近和精度，在同一提取的充分晚外盒内取各自充分细的相容格，再增长物理层。沿用指定支撑相、共同四体积减法、全部电通量与平移标记、原重数和首根一份。若极慢标量维数不足的分支给出同一 \(\Omega(X)\) 维空间上的 BA4，一切下端都对该空间全部单位向量一致。确实失去一致性即可选逐格反例，下面的证明适用于这样的序列。没有从 SV4 的未归一总费用本身推出 BA4。

## 2　把带括号的曲率控制在空间差分尺度

本节先设 \(q=O(1)\)。把 \(b\) 保持为原场变量。对任何固定偏移 \(a\) 和固定方向，有
\[
 \sum_x E_\rho\, |(Z_S)_{x+a,i}|^2 |b_j(x)|^2
             \le C(m/\beta+\|H\|^2/\beta^2).
 \tag{BA8}
\]
沿该力分量的单位右架导数分部，二阶势同边至多六，模平方的导数用 \(2|b||\nabla b|\)，再吸收一次。偏移事先指定，求和不乘体积。下文只用有限多个偏移。

固定一张面，略去 \(x,i,j\)，记
\[
 u=b_i,\quad v=b_j,\quad r=E_{ij},\quad s=E_{ji},\quad
 X_0=Y_{ij,i},\quad Y_0=Y_{ij,j},\quad R_p=\operatorname{Ad}_{P_{ij}} .
\]
此处 \(r,s\) 是两根颜色向量。WF21 四项恰为
\[
       (u,\ v+r,\ -R_p(u+s),\ -R_p v).
\]
故 \(\langle F,C\rangle=\langle F,\partial b\rangle\) 逐面成立，从而
\[
  \partial^* F=Z_S,\qquad
  R_p-I=c_{ij}\operatorname{ad}_F+\tfrac12\operatorname{ad}_F^2 .
 \tag{BA9}
\]
第一式对任意场成立。记 \(\mathscr D=\|D b\|\)。对 \(b_l\) 交换两步，得
\[
 \begin{split}
 [D_i,D_j]b_l&=(R_p-I)T_jT_i b_l,\\
 \|Y\|&\le C\mathscr D,\qquad
 \|\partial(D b_l)-Y_{\cdot,l}\|\le C\epsilon\mathscr D,\\
 \|\partial^* Y_{\cdot,l}-[Z_S,b_l]\|&\le C\epsilon\mathscr D,\qquad
 \|Y\|^2\le C\mathscr D(\beta^{-1/2}+\epsilon\mathscr D).
 \end{split}                                                     \tag{BA10}
\]
这里 \(D b_l=(D_i b_l)_i\)，\([Z_S,b_l]_i=[(Z_S)_i,b_l]\)。第一行把 \(T_jT_i b_l\) 换为 \(b_l\) 只付 \(C\epsilon\mathscr D\)，BA9 的二阶差至多 \(C\epsilon\|Y\|\)。由交换子本身的范数至多 \(C\mathscr D\) 即得第二行。第三行第一式用 \(T_i^*\) 保括号及 BA9，落在 \(b_l\) 的差分前有一份 \(F\)。最后把第二行同 \(Y\) 配对，作空间分部，用 BA8。没有将单独的 \(\beta E|F|^2\) 当成有界。

写
\[
 Q_{ij}=2\langle(R_p-I)T_j b_i,T_i b_j\rangle .
\]
空间分部给
\[
 \|\partial b\|^2+\|\delta b\|^2-\mathscr D^2
                   =E_\rho\sum_{x,i<j} Q_{ij}.                    \tag{BA11}
\]
确实每一对交叉项为 \(2(b_i,[T_i,T_j^*]b_j)_x\)，而
\([T_i,T_j^*]=T_j^*(R_p^{-1}-I)T_i\)。设 \(M_p=|r|+|s|+|X_0|+|Y_0|\)。直接代入四项得
\[
 \begin{aligned}
 C &= r-s-X_0-Y_0+O(\epsilon M_p),\\
 Q_{ij}&=2X_0\cdot v+2X_0\cdot r-2Y_0\cdot s-X_0\cdot Y_0
                                      +O(\epsilon M_p^2),\\
 F\cdot J&=2X_0\cdot v+(2X_0+Y_0)\cdot r-(X_0+2Y_0)\cdot s
                  -|X_0+Y_0|^2+O(\epsilon M_p^2).
 \end{aligned}                                                   \tag{BA12}
\]
第二行里的 \(2(c_{ij}-1)X_0\cdot v\) 也有该余量。对 \(F\ne0\)，只需 \(u,v\) 垂直于 \(F\) 的部分，故 \(|X_0\cdot v|\le |X_0||Y_0|/(2|F|)\)。最后一行在 \((u,v,-u,-v)\) 处，四个增量的括号系数依次为 \(u,2u+v,u+2v,v\)。这一步保留了所有平行搬运的一阶变化。

由 WF4、21 和 BA4，
\[
 \mathcal J(b)=\|H\|^2+2m+\beta\|C\|^2+o(1)=O(1).
 \tag{BA13}
\]
用 BA11–12 先作粗估
\[
 \mathscr D^2\le C/\beta+C\mathscr D\|Y\|+C\epsilon\mathscr D^2 .
\]
由 BA10 和 Young 不等式吸收，得 \(\mathscr D\le C/\sqrt\beta\)。以下保留精确系数。令
\[
 K_p=-(2X_0+3Y_0)\cdot r+(3X_0+2Y_0)\cdot s
              +2|X_0|^2+2|Y_0|^2+3 X_0\cdot Y_0.
\]
BA11–12 给
\[
 \boxed{\quad \beta\|D b\|^2=\beta\|C\|^2+\mathcal J(b)
                    -\beta E_\rho\sum_p K_p+o(1).\quad}           \tag{BA14}
\]
即使只作粗估，先留下 \(F\cdot J\) 的符号也很重要。用 \(\epsilon m\) 直接支付，会在这一行多出 \(\beta\epsilon\)。

## 3　微分 Gauss 和一形式方程同时确定核

本节可只假定 \(m+\|H\|^2=O(1)\)，同时保留 BA4 的三项。此时由 WF4、21 和 \(|F|\le\epsilon\) 先得 \(\|C\|=o(1)\)，由 BA11 和 \(\|C-\partial b\|\le C\epsilon\sqrt m\) 得 \(\|D b\|=o(1)\)。这里的粗估不乘 \(\beta\)。

### 3.1　先把方程微分一次

令 \(\bar b=e^{-H_1}b,\ \bar H=\nabla\bar b\)。由于 \(\|B\|_{\rm op}\le24\)，对任意一形式 \(w\) 有 \(\|\nabla w\|^2\le\beta(\mathfrak h(w)+24\|w\|^2)\)。谱定理与 BA4 给
\[
 \sqrt\beta\|\bar b-b\|+\|\bar H-H\|
      +\sqrt\beta\|H_1\bar b\|+\|\nabla H_1\bar b\|=o(1).
 \tag{BA15}
\]
例如 \(x^j e^{-2x}\le C_jx\) 用 \(j=2,3\)。不对原截断的二阶导数加假设。对矩阵 \(W\) 记 \(L_\rho W=\nabla_\rho^*\nabla W\)，两个指标都用联络。逐一微分 BA1，
\[
 \beta^{-1}L_\rho\bar H+B\bar H+\bar H B+\mathcal B(b)=o_{L^2}(1),
 \qquad \mathcal B(b)a=(\nabla_a B)b,\qquad
 \beta^{-1}\|\nabla\bar H\|^2=O(1).
 \tag{BA16}
\]
为核对余项，在一点取正规架。漂移 \(\nabla_{Z_S}\bar b\) 的导数给 \(\nabla_{Z_S}\bar H,\bar H B\) 及 \(R(\,\cdot\,,Z_S)\bar b\)。最后一项每边只取同边的力乘同边分量，BA8、15 给 \(o(1)\)。无权粗 Laplace 与一次导数交换时，交换两对协变微分给曲率乘 \(\bar H\) 和曲率导数乘 \(\bar b\)。积三球曲率平行，非零项的指标都在同一球，故范数至多 \(C\|\bar H\|\)，乘 \(\beta^{-1}\) 后消失。势的三阶张量只在一面四根内出现，单面三阶有界、交叠有界，故 \(\|\mathcal B(w)\|\le C\|w\|\)。以 BA15 换回 \(b\) 后，取 \(\bar H\) 内积即得末项。

点规等变性的微分是精确的。设 \(d_0 z=(z_x-T_i z(x))_{x,i}\)，则
\[
               (H d_0 z)_i(x)
                  =-\tfrac12\operatorname{ad}_{b_i(x)}
                               (z_x+T_i z(x)).
 \tag{BA17}
\]
普通右架导数为 \([z_x,b_i]\)，联络再减去 \([z_x-T_i z,b_i]/2\)。无需对水平残差另求导。

### 3.2　固定路的测试方式

在任一顶点 \(x\)，写 \(v_i=b_i(x)\)，\(B_i=\operatorname{ad}_{v_i}\)。\(\operatorname{tr} B_i^\top B_j=8v_i\cdot v_j\)。\(B_i\) 有方向下标，区别于作用 Hessian \(B\)。以下积分符号
\[
 [V,W]_b=E_\rho\sum_x\int\operatorname{Re}\operatorname{tr}
                 (V(k;v)^* W(k;v))\,dk/(2\pi)^4
\]
只涉及四乘四 Gram 数据 \(E_\rho\sum_x b_i(x)\cdot b_j(x)\)，并可再按列求和。使用矩阵乘子 \(W(k;v)\)，其色块为各 \(B_i\) 的标量线性组合。先取有限路。输入输出按各自起点作普通 Fourier 变换时，每块系数为三角多项式。为简记，以下把顶点放在 \(x\)，边放在 \(x+\hat i/2\)，面和 \(E_{ij}\) 放在 \(x+(\hat i+\hat j)/2\)。即从起点乘子左乘 \(e^{-ik\cdot\xi_{\rm 出}}\)，右乘 \(e^{ik\cdot\xi_{\rm 入}}\)，\(\xi\) 为该坐标偏置。还原起点后再取 Fourier 系数。每个核在位置 \(x\) 用当地 \(B_i\)，把输入沿预定有限路伴随搬到输出起点，所得原场矩阵记为 \(T_W(b)\)。

对固定的这些路，\(\|\nabla T_W(b)\|+\|T_W(b)\|\le C_W(\|H\|+\sqrt m)\)。矩阵对两个自由空间标号求和，但每行、列只有有限个块。以下替换的误差在矩阵 \(L^2\) 中为 \(o(1)\)。

1. 同一端点的两条预定路可互换，因它们围成的格路只用固定个小面，作用在带 \(b\) 的系数上误差至多 \(C_W\epsilon\sqrt m\)。在计算中也可把各邻点的 \(b_i\) 先搬到 \(x\) 再换为 \(v_i\)，由 \(\|D b\|=o(1)\)。
2. 因而有限矩阵的内积等于相应的 \([V,W]_b+o(1)\)，转置可换成星号。任一固定光滑点规协变的有限路线性算子作用于这些矩阵，可在相乘的乘子中取其平坦值。具体可在固定盒上用一棵树令树边为一，每条余边是固定数目的小面乘积，所有色块对树规中的边连续。上述论断只用在含 \(b\) 的测试矩阵一侧，未把 \(H\) 逐场替成常矩阵。
3. 把 BA16 与 \(T_W(b)\) 配对，首项由一次分部及 BA16 末项为 \(o(1)\)。\(\mathcal B(b)\) 是固定光滑局部线性式，亦可按前两条取平坦值。

### 3.3　平坦乘子与唯一解

写
\[
 \begin{gathered}
 s_i=2\sin(k_i/2),\qquad a_i=\cos(k_i/2),\qquad r=\sum_i s_i^2,\qquad
 t_i=-\mathrm i a_iB_i,\quad w=\sum_i s_i t_i,\\
 d_k z=\mathrm i s\wedge z,\qquad K=d_k^*d_k=rI-ss^\top,\qquad
 \dot K=2w I-st^\top-ts^\top .
 \end{gathered}                                                   \tag{BA18}
\]
向量 \(s,t\) 的转置只作用于轴指标。\(s_i\) 为实标量，\(t_i\) 是 Hermitian 色块。\(K\) 是 \(B\) 的平坦值，\(\dot K\) 是 \(\mathcal B(v)\) 的平坦值。为验证后者，输入右架速度 \(z\)，使常方向 \(v\) 在配置流形沿 \(z\) 平行。此时 \(v_i\) 的普通右架导数为 \([z_i,v_i]/2=-B_i z_i/2\)。在平坦场逐项导四个 \(u_l\)，合计得到
\[
  M_{ij} z=\mathrm i(t_i z_j-t_j z_i)
                         +\tfrac12(B_i+B_j)(d_k z)_{ij}.
 \tag{BA19}
\]
例如 \(B_i\) 的系数在起点坐标为 \(\tfrac12(\partial z)_{ij}+\tfrac12(z_j(x+i)+z_j(x))\)，\(B_j\) 的系数为 \(\tfrac12(\partial z)_{ij}-\tfrac12(z_i(x+j)+z_i(x))\)。平坦场上 \(Z_S=0\)，故 \(\nabla^3 S\) 全对称。沿常方向 \(v\) 作三次微分，因 \(\partial v=0\)，得到 \(d_k^*M+M^*d_k\)。BA19 末项在此式相消，得到 BA18 的 \(\dot K\)。计算 \(\|C\|^2\) 时末项仍须保留。

由 BA16–18，对每个固定有限路测试有
\[
 \langle H,T_W(b)\rangle=[\mathcal H,W]_b+o(1),\qquad
 \boxed{\qquad \mathcal H(k;v)=
              \frac{st^\top+ts^\top-w I}{r} .\qquad}             \tag{BA20}
\]
这里的 \(r=0\) 为零测集。给出从弱方程到此式的细节。取任意子列再取 Gram 矩阵收敛及可数稠密测试收敛的子列。由 Cauchy，极限泛函在极限 \([\, ,\,]\) 的空间上连续，按零范数取商。可看成对 Gram 矩阵作平方根后，有限个色系数的普通 Fourier \(L^2\)。任一零方向都同时消去，起点三角多项式稠密。以 \(H_\infty\) 表示该泛函。BA16 的两个乘法项允许把 \(B\) 移到测试一侧，得 \(K H_\infty+H_\infty K=-\dot K\)。对 BA17 同样用从顶点到边的测试，\(d_0\) 在平坦场为 \(-\mathrm i s\)，故 \(H_\infty s=t\)。这些式子均在刚才的系数空间中几乎处处成立。横向投影 \(P=I-ss^\top/r\) 给 \(P H_\infty P=-wP/r\)。混合块由第一式已定，纵纵块由第二式确定。代回恰为 BA20，范数至多 \(C|v|/\sqrt r\) 可平方积分。任一子列均有此结论，故可直接使用当格的 Gram 数据。

## 4　力的有限线性组合和三份正平方

以下除特别说明外恢复 \(q=O(1)\)。记 \(G_N(r)=16^{-1}\sum_{j=0}^{N-1}(1-r/16)^j\)，\(N\) 是固定正整数，最后才使 \(N\to\infty\)。由 \(0\le r\le16\)，有 \(0\le rG_N\le1\)，离零点时 \(rG_N\to1\)。将 BA20 分母的 \(1/r\) 替为 \(G_N\) 得有限乘子 \(\mathcal H_N\)。定义
\[
 \begin{aligned}
 \mathcal Y_{ij,l}z&=-B_l(d_kz)_{ij},\\
 \mathcal E_{ij}z&=\mathrm i s_i\mathcal H_j z-a_j B_j z_i
                                     +\tfrac12\mathcal Y_{ij,j}z,\\
 \mathcal C_{ij}z&=(d_k\mathcal H z)_{ij}+M_{ij}z,\qquad
 \mathcal C_{ij}^{\circ,\rm lin}z
              =\mathcal C_{ij}z-\tfrac12(B_i+B_j)(d_k z)_{ij}.
 \end{aligned}                                                    \tag{BA21}
\]
其中 \(\mathcal H_j\) 是行。对 \(\mathcal E,\mathcal C,\mathcal C^{\circ,\rm lin}\) 加下标 \(N\) 表示只把 \(\mathcal H\) 改为 \(\mathcal H_N\)，\(\mathcal Y_N=\mathcal Y\)。这些修正的有限乘子按 §3.2 还原起点坐标后确是三角多项式。例如 \(\mathcal E_{ij}\) 后两项合为
\(-B_j(e^{-\mathrm i k_j/2}z_i+\mathrm i s_i z_j/2)\)，正是 \(D_i b_j\) 微分中搬运和右架导数两项。单删后一项会改变空间常数。所有未截的 BA21 乘子都消去输入 \(s\)。

写 \(g=\sqrt\beta Z_S\)。对于任一非负误差 \(\xi_{N,\beta}\)，下文 \(\xi=o_*(1)\) 表示 \(\lim_{N\to\infty}\limsup_{\rm 原列}\xi_{N,\beta}=0\)，有符号误差先取绝对值。定义
\[
 \begin{split}
 R^H_N &= H-T_{\mathcal H_N}(b),\\
 R^W_N &=\sqrt\beta\,W-T_{G_N\mathcal W_N}(b)g,\qquad
            W=Y,E,C,\mathcal C^\circ .
 \end{split}
\]
最后一项对应 \(\mathcal W=\mathcal C^{\circ,\rm lin}\)。将证
\[
 \boxed{\quad
 \|R_N^H\|^2=h+o_*(1),\quad
 \|R_N^C\|^2=\|R_N^{\mathcal C^\circ}\|^2+o_*(1)=c+o_*(1),\quad
 \|R_N^Y\|^2=o_*(1),\quad
 \|R_N^E\|^2=h+2c+o_*(1).
 \quad}                                                         \tag{BA22}
\]
对 \(H\) 一项单独只需 §3 的较弱上端。

### 4.1　两次原律分部，逐项保留力和分量的相关

对任意预定有限路测试 \(U,V\)，
\[
 \begin{aligned}
 \langle T_U(b)g,T_V(b)g\rangle&=[U,VK]_b+o(1),\\
 \langle\sqrt\beta W,T_U(b)g\rangle&=[\mathcal W,U]_b+o(1).
 \end{aligned}                                                    \tag{BA23}
\]
第一式把一个 \(\beta Z_S\) 分部。导数落在另一份力上给 \(B\)，右架与联络相差同边力乘有界矩阵。落在 \(T_U,T_V\) 上的项至多
\(C_{U,V}\beta^{-1/2}(\|H\|+\sqrt m)\)，由 BA8 和固定路求和的 Cauchy 得到。得到平坦值时，仍只需 §3.2 的替换。第二式把 \(\beta Z_S\) 分部，导数落在测试上至多 \(C_U\|W\|(\|H\|+\sqrt m)=o(1)\)。导数落在 \(W\) 上，乘 \(b\) 的局部项按 §3.2 取平坦值，含 \(H\) 的项把有限路系数移至测试一侧再用 BA20。\(Y\) 给 \([d_kz,v_l]\)，\(E\) 给 BA21 第二行，\(C\) 给 BA19 及 \(d_k\mathcal H\)。因 \(W=o(1)\)，输出标架的有界联络不影响结果。该分部没有把 \(b\) 视为独立于 \(g\)。

对 \(U=G_N\mathcal W_N\) 用 BA23。由于 \(K=rP,\ \mathcal W P=\mathcal W\)，两项的极限都等于
\(\int\operatorname{tr}\mathcal W^*\mathcal W/r\)，仍按 \(E_\rho\sum_x\) 计。控制函数为 \(C|v|^2/r\)，因 BA21 中 \(\mathcal H_N\) 始终乘了一份 \(s\)。类似地 BA20 给 \(H\) 的投影。具体为
\[
 \begin{aligned}
 \|H\|^2-\|R_N^H\|^2&=[\mathcal H,\mathcal H]_b+o_*(1),\\
 \beta\|W\|^2-\|R_N^W\|^2&=[\mathcal W,\mathcal W/r]_b+o_*(1).
 \end{aligned}                                                   \tag{BA24}
\]
这也证明各有限路近似扣款在先取原列上极限的范数中随 \(N\) 是 Cauchy 列。对于任何固定的另一份测试，BA23 给剩余量 \(R_N^W\) 与该测试乘力的内积为 \(o_*(1)\)。

### 4.2　曲率乘颜色的剩余平方恰为零

BA10 和 \(\sqrt\beta\mathscr D=O(1)\) 给
\[
 \beta\|Y\|^2
     =\sum_l\langle \sqrt\beta E_{\cdot,l},[g,b_l]\rangle+o(1)
     =[\mathcal Y,\mathcal Y/r]_b+o(1).
 \tag{BA25}
\]
末式核对如下。把 \(E_{i,l}\) 的中心从 \(x+(\hat i+\hat l)/2\) 改到 \(x+\hat i/2\)，用 \(\mathcal E'_{\cdot,l}=e^{\mathrm i k_l/2}\mathcal E_{\cdot,l}\)。BA21 直接给 \(d_k\mathcal E'_{\cdot,l}=\mathcal Y_{\cdot,l}\)。后者等于 \(-B_l d_k\)，而 \(\mathcal E'_{\cdot,l}P=\mathcal E'_{\cdot,l}\)。于是 BA23 的配对 \([\mathcal E'_{\cdot,l},-B_l I]_b\) 恰为 \([\mathcal Y_{\cdot,l},\mathcal Y_{\cdot,l}/r]_b\)。这和 BA24 一起证明 \(\|R_N^Y\|=o_*(1)\)。因此 \(Y\) 与 \(E,C\) 的交叉项都能用 BA21 的乘子除以 \(r\) 后配对，哪怕 \(E,C\) 本身还有未知的剩余量。

### 4.3　四维常数

记 \(n=s/\sqrt r,\ t_\parallel=nn^\top t,\ t_\perp=Pt\)。以 \(|t|^2=\sum_i\|t_i\|_{\rm HS}^2\) 计所有色，仍用单位质量的动量积分。三个基本积分是
\[
 \int s_i^2/r=1/4,\qquad
 \int a_i^2/r=g_4-1/16,\qquad
 \int a_i^2s_i^2/r^2=\tfrac12(g_4-1/8).
 \tag{BA26}
\]
后式对 \(\sin k_i/r\) 作一次分部，零点挖半径 \(\xi\) 的球，边界通量为 \(O(\xi^2)\)。不同轴的 \(a_i s_i a_j s_j/r^2\) 由奇偶积分为零。因此 \(E_\rho\sum_x\int |t|^2/r=(8g_4-1/2)m\)，平行部分为 \((4g_4-1/2)m\)。

* 在 \(n\) 和三个横向上写 BA20，有 \(\|\mathcal H\|_{\rm HS}^2=(2|t|^2+2|t_\parallel|^2)/r\)，积分为 \((24g_4-2)m\)。这里的 \(2\) 刚好配上积三球 Ricci。
* 对横向输入 \(z\)，\(\mathcal C^{\circ,\rm lin}z=\mathrm i t_\perp\wedge z\)。横向三维给 \(\|\mathcal C^{\circ,\rm lin}\|^2=2|t_\perp|^2\)，除以 \(r\) 积分为 \(8g_4m\)。BA19 末项为纯虚乘子，其余为实，故无实交叉。每面多出 \(\|B_i+B_j\|_{\rm HS}^2\int(s_i^2+s_j^2)/(4r)=|v_i+v_j|^2\)，总计 \(A(b)\)。在原场，BA12 给 \(C-\mathcal C^\circ=-(Y_{ij,i}+Y_{ij,j})/2+O_{L^2}(\epsilon/\sqrt\beta)\)。由 BA25，二者剩余场之差为 \(o_*(1)\)。
* 空间导数可独立核算。对横向输入 \(z\)，BA21 第二行的前两项 \(\mathrm i s_i\mathcal H_j z,-a_j B_j z_i\) 在 \(i\) 上正交，第三项纯虚。平方除 \(r\) 后，第一项计横横三份和纵横一份，给 \(\|\mathcal H P\|_{\rm HS}^2=(|t|^2+2|t_\parallel|^2)/r\)。第二项为 \(3|t|^2/r\)，第三项积分为 \(3m\)。三者积分分别为 \((16g_4-3/2)m,(24g_4-3/2)m,3m\)，合计 \(40g_4m\)。

最后在 BA14 中算 \(K_p\)。对固定 \(i<j\)，以 \((b_l,b_j)\) 表示含 \(E_\rho\sum_x\) 的内积。BA21、23、25 与 \(\int(s_i^2+s_j^2)/r=1/2\) 给
\[
 \begin{split}
 \beta\langle Y_{ij,l},Y_{ij,k}\rangle&=4(b_l,b_k)+o(1),\\
 \beta\langle Y_{ij,l},E_{ij}\rangle&=2(b_l,b_j)+o(1),\\
 \beta\langle Y_{ij,l},E_{ji}\rangle&=-2(b_l,b_i)+o(1).
 \end{split}                                                     \tag{BA27}
\]
后两式只剩下 BA21 的纯虚项。代入 \(K_p\) 得 \(\beta E_\rho\sum_p K_p=2A(b)+o(1)\)。BA13、14、24 即给 BA7、22。

对单位向量若 \(q\) 有界，BA6 已证。若 \(q\to\infty\)，除以 \(\sqrt q\) 后 \(m\to0,\ h+c=1+o(1)\)。还原后 \(\mathcal J(b)/q\to1,\ \beta\|D b\|^2/q\) 的下极限至少一、上极限至多二。若只查 \(H\) 下端，一条反例子列必有 \(\|H\|=O(1)\)，直接用 §3 和 BA24 第一行即可。因而 BA6 不需要先加任何费用上界。另在 \(q\) 有界时，对格的四根轴独立决定是否反向。负轴分量是 \(-T_i^* b_i\)，距 \(-b_i\) 的范数为 \(o(1)\)。重标后仍满足 BA4，每根方向的 \(C\) 变化只多有限个 \([F,\cdot]\) 搬运项，由 BA10 可知相应 \(q\) 也有界。对 BA6 取十六种反向的平均，\(A(b)\) 平均为 \(3+o(1)\)。即使 \(q\) 无界，也可对十六种轴各自用 BA6，并由 \(\|D b\|=o(1)\) 换回。此处最后这个粗界只用 BA4、WF4、21 和 BA11。

## 5　从一块固定的力读出整个领先括号

令
\[
  F^{(N)}=F-\partial G_N(A_U)\partial^*F
             =F-\partial G_N(A_U)Z_S .
\]
这里 \(A_U\) 逐方向作用于边的起点。没有把非交换场上这两个部分假定为正交投影。对 \(q=O(1)\) 有
\[
 \boxed{\begin{aligned}
 -\beta E_\rho\sum_p (F_p-F^{(N)}_p)\cdot J_p
                  &=32g_4m+A(b)+o_*(1),\\
 \beta\sum_{i<j,l}\|[F_{ij}^{(N)},b_l]\|^2&=o_*(1),\\
 -2\beta E_\rho\sum_{x,i<j}F^{(N)}_{ij}\cdot[b_i,b_j]
                  &=h+c+o_*(1).
 \end{aligned}}                                                  \tag{BA28}
\]
第一行用的是固定半径的路再放大半径。第三行保留了有符号的一次相关，不能用第二行的平方小量删掉第三行的 \(\beta\)。

**第一行的直接分部。** 由 BA9 和 Haar 分部，左边是
\(-E_\rho\operatorname{div}(G_N(A_U)\partial^*J)\)，这里散度无权。固定 \(N\) 先取原列。导数落在 \(G_N(A_U)\partial^*\) 上时，平坦值是对 \(J_0=2[v_i,v_j]\) 的单次伴随插入，输入色求迹为零。也可在导 \(G_N\) 时直接用平坦的 \(\partial^*J_0=0\)。其余误差由 \(\|D b\|=o(1)\)、小面支撑及 §3.2 消失。导数落在 \(J\) 的两个速度之一时，用 BA20 即可取平坦乘子。另有搬运的导数。

具体地，在平坦场对 \(z\) 微分，把普通右架导数写成 \(\mathcal H_i z-B_i z_i/2\)。用 BA12 后的四个系数，
\[
 \dot J_{ij}=(B_i+B_j)\mathcal C_{ij}
          +2(a_i B_i\mathcal H_j-a_j B_j\mathcal H_i)
          -\tfrac12 B_iB_j(d_k)_{ij}
                    \quad\text{在逐输入色求迹下}.                  \tag{BA29}
\]
为看清末项，令 \(z_i^+=z_i(x+j),\ z_j^+=z_j(x+i)\)。扣除第一项，余式为 \(B_i(\dot u_2-\dot u_4)+B_j(\dot u_3-\dot u_1)\)。两份搬运和联络给 \(B_iB_j\) 与 \(B_jB_i\) 的系数分别为
\(-\tfrac12(z_j^++z_j)-z_i-\partial z\) 和
\(\tfrac12(z_i^++z_i)+z_i+z_j^+-z_i^+\)。色迹相同，系数之和为 \(-\partial z/2\)。BA29 不作为逐色矩阵等式使用。

计算 \(\int\operatorname{Re}\operatorname{tr}\, G_N d_k^*\dot J\)，最后令 \(N\to\infty\)。BA29 第一和末项合计
\[
   \tfrac14\sum_{i<j}\operatorname{tr}(B_i^2+B_j^2+B_iB_j)
 \quad\text{在 }E_\rho\sum_x\text{ 后为 } -3m-A(b).
\]
中项用 \(L_{ij}=s_i e_j-s_j e_i\)，有
\[
  \mathcal H_j L_{ij}
    =-\big((s_i^2+s_j^2)t_i+s_i\sum_{\ell\ne i,j}s_\ell t_\ell\big)/r .
\]
交换 \(i,j\) 同时反号便给 \(\mathcal H_i L_{ij}\)。混轴奇项积分为零，余下按 BA26 为
\[
       -16m\int a_i^2(1/r+2s_i^2/r^2)=-32g_4m+3m
\]
（任选一根 \(i\)）。上述积分可用 \(C|v|^2/r\) 控制。取负号得到 BA28 首行。

第二行由 BA25 及 \(Y\) 的有限近似得到。事实上 \(-B_l\partial G_N(A_U)g\) 就是 BA22 中 \(\mathcal Y\) 的一种有限路实现。不同预定路的差只乘局部小面，BA8 允许这种替换。最后对 \(F^{(N)}\cdot(J-2[u,v])\) 展开四个 \(u_r\)。线性项是一份 \([F^{(N)},b_l]\) 乘 \(O(M_p)\)，其 \(\beta\) 倍总和由第二行和 BA10 控制。二次项用固定 \(N\) 时在 \(M_p\ne0\) 处 \(|F^{(N)}|\le C_N\epsilon\)，因 BA9 只读有限路。结合 BA7 即得第三行。

## 6　饱和与空间上缓变的剩余量

这里的 \(D\) 在矩阵上只移动输出边的起点，输入边保持原编号。对 \(q=O(1)\)，
\[
 \boxed{\begin{aligned}
  \|D R_N^H\|+\|D R_N^E\|+\|D R_N^C\|&=o_*(1),\\
  \beta^{-1/2}\big(\|\nabla(\bar H-T_{\mathcal H_N}(b))\|
                  +\|\nabla R_N^E\|+\|\nabla R_N^C\|\big)&=o_*(1),\\
  \|\sqrt\beta\, B b+T_{\mathcal H_N}(b)g\|&=o_*(1).
 \end{aligned}}                                                  \tag{BA30}
\]
首行 \(H\) 项和第二行的 \(\bar H\) 项只要求 §3 的较弱上端。对 \(H\) 多作一次配置空间导数时使用平滑量。

**矩阵的能量。** 在 BA16 中与 \(\bar H\) 配对。右端 \(-\langle\mathcal B(b),\bar H\rangle\) 由 BA20 等于 \(-[\dot K,\mathcal H]_b+o(1)=2[d_k\mathcal H,d_k\mathcal H]_b+o(1)\)。左端的 \(\bar H\) 在两个 \(B\) 项中换为 \(H\)，误差 \(o(1)\)。由 \(\|H-H^\top\|\le\sqrt2\|db\|=o(1)\)，两项相等到 \(o(1)\)。对每一列使用 BA4 输出支撑和 WF21，有 \(\langle H,BH\rangle=\|\partial H\|^2+o(1)\)，误差至多 \(C\epsilon\|H\|^2\)。以 BA20 测试交叉项并用有限近似，得到
\[
       \beta^{-1}\|\nabla\bar H\|^2+2\|\partial R_N^H\|^2=o_*(1).
\]
BA17 与 \(\mathcal H s=t\) 给 \(\|R_N^H d_0\|=o_*(1)\)。由于 \(\mathcal H_N=\mathcal H_N^*\)，按 §3.2 转置得 \(\|\delta R_N^H\|=o_*(1)\)。对每列用 BA11，交换子项至多 \(C_N\epsilon(\|H\|^2+m)\)。这证明 BA30 的两份矩阵导数。

现在记 \(W=\bar H-T_{\mathcal H_N}(b)\)。加权散度沿矩阵输入指标取。交换一次协变导数给
\[
  \|\nabla_\rho^* W\|^2
     \le\|\nabla W\|^2+C\|W\|^2+\beta\langle W,W B\rangle .
\]
具体地把第一份散度移至第二份上，交换两次导数，主项是 \(\sum_{a,j}\langle\nabla_a W_{\cdot j},\nabla_j W_{\cdot a}\rangle\)，漂移导数给所示 \(B\) 项。曲率在输入、输出各作用一次，积球仅同边有贡献。右侧末项除以 \(\beta\) 后为 \(o_*(1)\)，由转置和上一段的 \(\partial R_N^H\) 得到。故 \(\beta^{-1/2}\|\nabla_\rho^* W\|=o_*(1)\)。对固定 \(N\)，\(\beta^{-1/2}\nabla_\rho^* T_{\mathcal H_N}(b)\) 等于 \(T_{\mathcal H_N}(b)g+o(1)\)，无权散度只用有限根的导数。代回 BA15 的一形式方程即得 BA30 末行。

**空间导数的剩余场。** 下面称一列场可由力近似，是指对每个精度，能用一个固定有限路的 \(T_U(b)g\) 使其差的范数沿原列上极限低于该精度。由 BA23，固定平移、伴随搬运和固定的协变差保持此性质。若固定的这种线性算子 \(P_0\) 使 \(P_0(\sqrt\beta E)\) 可由力近似，则 \(\|P_0 R_N^E\|=o_*(1)\)。确实 BA24 后的弱正交用于 \(P_0^* T_U(b)g\)；而 \(P_0T_{G_N\mathcal E_N}(b)g\) 在先取原列上极限的范数中是 Cauchy 列，故可先用一个固定近似代替，再让其精度趋零。

按 BA10、25，边列 \(E_{\cdot,l}\) 的 \(\sqrt\beta\) 倍旋度可由力近似。其散度是 \(\sqrt\beta A_U b_l\)，也有此性质。为证，极化 WF21，把 \(B b\) 分为 \(C_U^* c C_U b\) 和有序括号矩阵乘 \(b\)，其中 \(C_U b=C\)。前者乘 \(\sqrt\beta\) 后与 \(\sqrt\beta\partial^* C\) 相差 \(o(1)\)，因 \(C_U-\partial\) 在触及支撑处块范数为 \(O(\epsilon)\)。后者每项为搬运后的 \([F_p,\tau b_j]\) 再作一次正交搬运，\(\tau b_j\) 是相邻分量。把它换为面起点的 \(b_j\) 付 \(C\epsilon\sqrt\beta\mathscr D=o(1)\)，由 BA25 可由力近似。再用 BA12 和 BA30 末行，得到 \(\sqrt\beta\partial^*\partial b\) 可由力近似。BA11 的算子版
\[
  (\partial^*\partial b)_i+D_i\delta b
      = A_U b_i+\sum_{j\ne i}[T_i,T_j^*]b_j
\]
中交换子由 BA11 前后的因子分解和 BA9 也是搬运的 \(Y\) 加 \(O_{L^2}(\epsilon\mathscr D)\)。由 BA4 得证。于是 \(R_N^E\) 的各列旋度和散度皆为 \(o_*(1)\)。再用 BA11，固定 \(N\) 时所有非零输出都有小面邻域，得 \(\|D R_N^E\|=o_*(1)\)。BA12 和 BA25 即给 \(C\) 的同一结论。还得到
\[
 \Big\|\sum_i(R_N^E)_{ii}\Big\|=o_*(1),\qquad
 \big\|R_N^C-((R_N^E)_{ij}-(R_N^E)_{ji})_{i<j}\big\|=o_*(1).
 \tag{BA31}
\]
前式用 \(\delta b=-\sum_i T_i^* E_{ii}\) 和刚证的空间差。故 \(R_N^E\) 的反对称部平方为 \(c/2+o_*(1)\)，无迹对称部平方为 \(h+3c/2+o_*(1)\)。

**配置导数。** 对 \(W=E,C\)，沿配置求导的线性部分为 \(D H\) 或 \(C_U H\)，其余为有限路乘 \(b\)。由 \(D R_N^H=o_*(1)\)，可在这些线性部分把 \(H\) 换成 \(T_{\mathcal H_N}(b)\)。因此 \(\nabla W=T_{\mathcal W_N}(b)+o_*(1)\)，对 \(C\) 用 BA19。另一方面
\[
 \beta^{-1/2}\nabla\big(T_{G_N\mathcal W_N}(b)g\big)
             =T_{G_N\mathcal W_N K}(b)+o(1)
\]
对固定 \(N\) 成立。作用在测试上的导数前含局部力，该处有 \(b\) 或 \(H\) 的输出，故代价至多 \(C_N\epsilon(\sqrt m+\|H\|)\)。导数落在力上用 \(B\) 和 §3.2。因 \(\mathcal W P=\mathcal W\)，右端和 \(T_{\mathcal W_N}(b)\) 相差 \(o_*(1)\)。这证明 BA30 其余两项。

BA22 和 BA30 给出两种等价的饱和检验。单位形式上 \(\mathcal J(b)-32g_4-A(b)\to0\) 或 \(\beta\|Db\|^2-40g_4\to0\)，任一项成立先迫使 \(q=O(1)\)，再迫使 \(h,c\to0\)，于是另一项也成立。此时三份场的局部力近似误差同时趋零。如果剩余量有正下端，则在 BA30 中保留下来的是同时沿固定格步缓变、在配置尺度 \(\beta^{-1/2}\) 上导数趋零的场。

## 7　固定偏移与不能砍去的远部

### 7.1　同边项消失，一顶点上的全部异边块

只要求 §3 的较弱上端。令 \(H^0_{ij}(z;v)\) 是 BA20 还原到起点后，从 \(x+z\) 的 \(j\) 向输入到 \(x\) 的 \(i\) 向输出的核，输入照旧以预定有限路搬到 \(x\)。对任一固定 \(z\)，
\[
 \sum_x E_\rho\|H_{(x,i),(x+z,j)}
                  -H^0_{ij}(z;b(x))\,\tau_{x\leftarrow x+z}\|^2=o(1).
 \tag{BA32}
\]
事实上先用 \(R_N^H\)。把输出起点沿有限路移动至边长 \(l\) 盒中任一点，保持输入边不动，对移动后的模平方取均值，上端为
\(2l^{-4}\|R_N^H\|^2+C_l\|D R_N^H\|^2\)，因为所有原输入边逐一相异。先在固定 \(l\) 用 BA30，再增 \(l\)。BA20 的截断系数按 \(L^2\) 收敛，给 BA32。

立刻有 \(\sum_e\|H_{ee}\|^2=o(1)\)。更具体地，把一个顶点上的八条边都按出边写，反行时还要转换输入、输出色架。对任一行 \(i\)，把 \(B_i\) 也按出边的 \(b_i\) 取，记 \(-i\) 为同一轴反向的另一条出边。BA32 给
\[
 H_{ii}=o_{L^2}(1),\qquad
 H_{i,-i}=-b_* B_i+o_{L^2}(1),\qquad
 H_{ij}=a_*(B_j-B_i)+o_{L^2}(1)\quad (j\ne i,-i),
\]
\[
 b_*=\int \frac{\sin^2 k_i}{r},\qquad
 a_*=\tfrac12\int\frac{s_i^2 a_j^2}{r},\qquad 6a_*+b_*=\tfrac12 .
\]
这些误差平方均可按全体顶点求和。确实同边项由奇偶为零，异轴同起点的乘子多出 \(e^{\mathrm i(k_i-k_j)/2}\)，同轴反向多出 \(-e^{\mathrm i k_i}\)。再用 \(\int s_i^2=2\) 得末式。任意出边符号可由全轴反向再回原场得到，因 \(\|D b\|=o(1)\)。若 \(\|H\|\) 无界，可除以 \(\sqrt{m+\|H\|^2}\) 后使用，误差平方为原 \(m+\|H\|^2\) 的小量。WF7 的行和随之精确恢复。

### 7.2　逐场逐行的长程下端

只用等变与小面支撑。取任一
\[
        4\le N\le\min(R/4,L/8,\epsilon^{-1/2})
\]
的整数。对 \(e=(x,i)\)，令 \(d_g\) 为 \(x_g\) 到 \(x\) 的最短欧氏格距。则有绝对常数 \(C\)
\[
 \boxed{\quad
    \sum_{g:\ d_g\le N+1}d_g^2\,|H_{eg}|^2
                \ge \left(\frac4{\pi^2}\log N-C\right)|b_e|^2 .
 \quad}                                                         \tag{BA33}
\]
证明只需考虑 \(b_e\ne0\)。在以 \(x\) 为根的小盒中，按四个轴的固定次序走最短坐标路做树规。所有从 \(x\) 直接出发的边为一。对起点 \(z\) 的任一边，在树路末端插入此边并沿其它轴回移，至多需 \(C(1+|z-x|)\) 张小面。故此边伴随距一至多 \(C(1+|z-x|)\epsilon\)。

取标量 \(\phi(z)=[\log(N/\max(1,|z-x|))]_+\)。对 \(u\in\mathbb R^3\)，用 BA17 取 \(z\) 处的参数 \(\phi(z)u\)，记边值矩阵 \(W u=d_0(\phi u)\)。所有 \(d_g=0\) 的行严格为零，且
\[
 \|\operatorname{diag}_{d_g>0}(d_g^{-1}) W\|_{\rm op}^2
                 \le 2\pi^2\log N+C .
\]
确实标量差分一项在半径 \(2\) 到 \(N-1\) 内，每点四根相加并除以距离平方给 \(|z-x|^{-4}+O(|z-x|^{-5})\)。按单位立方与积分比较，得到三球面积 \(2\pi^2\) 的系数；两端剩余为 \(O(1)\)。树规误差的平方至多 \(C\epsilon^2 N^4\)，交叉项至多 \(C\epsilon N^2\)，直接按壳求和可见。BA17 给 \(H_{e,\cdot} W=-(\log N) B_i\)，其 Hilbert–Schmidt 范数平方为 \(8(\log N)^2|b_e|^2\)。左乘矩阵用 Hilbert–Schmidt 范数、右乘用算子范数即证。若 \(R\ge\beta^\gamma,\ 1-c_p\le\beta^{-\nu}\) 且 \(L\) 大于任意固定次幂，可取 \(\log N=\min(\gamma,\nu/4)\log\beta+O(1)\)。

### 7.3　取限后可读出的另一对数系数

单位形式且 \(\|H\|=O(1)\) 时，令 \(\Delta x_{eg}\) 为两起点的最短坐标差。由 BA32 保留任意固定有限个偏移再增长它们，
\[
 \liminf_{\rm 原列}
 \sum_{\ell=1}^4 E_\rho\sum_{e,g}
       |e^{\mathrm i p(\Delta x_{eg})_\ell}-1|^2 |H_{eg}|^2
      \ \ge\ \frac{10}{\pi^2}p^2\log(1/p)-C p^2 ,
 \qquad 0<p\le1/4.                                               \tag{BA34}
\]
确实右端来自起点乘子在 \(k+p e_\ell\) 与 \(k\) 的差平方积分。零点附近主项为
\(-\mathrm i(k B^\top+B k^\top-(k\cdot B)I)/|k|^2\)，这里 \(B\) 仅为四个 \(B_i\) 的列。余项及其梯度分别为 \(O(|v|),O(|v|/|k|)\)。对 \(k/|k|^2\) 的导数为正交反射除 \(|k|^2\)。对四份偏导平方相加，主项给 \(10\sum_i\|B_i\|_{\rm HS}^2/|k|^4=80|v|^2/|k|^4\)。半径 \(2p\) 内按两个奇点估计共 \(O(p^2)|v|^2\)，其外用主项二阶导数 \(O(|v|/|k|^3)\) 的 Taylor 余项，平方和交叉的积分也只误 \(O(p^2)|v|^2\)。乘 \(2\pi^2/(2\pi)^4\) 并求和给 BA34。这里先固定 \(p\)，所以不能把 BA33 的系数直接改为 \(10/\pi^2\)，也不能在此代入 \(2\pi/L\)。

## 8　同一根律上恢复三色全部面波动

这一节另用 [U2、92](../physical-uniform147/README.md) 的原胞压强比较。先假定 BA4 及
\[
 \begin{split}
 &q=O(1),\qquad \epsilon\le C\beta^{-1/6}\log\beta,\qquad
       \log L=O(\beta),\quad L\ge 2\lceil(2\beta)^3\rceil,\\
 &\sup_U\sum_{x,i}|b_i(x)|^2\le e^{C\beta}.
 \end{split}                                                     \tag{BA35}
\]
不要求 \(m\) 有正下界。[SU3、23](../physical-screen165/README.md) 的单位向量除以 \(\sqrt q\) 可用此式。确实未截向量为 \(w=D_t z\)，由公共标签闭支撑互斥、保留各号的质量下端和 [PF36](../physical-force163/README.md)，有 \(\sup |w|^2\le C X |z|^2\)。取截后单位向量时 \(|z|^2\le 2XL^2/\eta\)，这里 \(\log(XL/\eta)=O(\beta)\)。乘子模至多一，除以单位向量的 \(\sqrt q\ge1\) 仍保持上界。

### 8.1　用大块上端和四维 Sobolev 不等式控制抽根偏差

令 \(u(x)=|b(x)|=(\sum_i|b_i(x)|^2)^{1/2}\)。对任意固定偏移 \(z\)，
\[
 \boxed{\quad
  \beta E_\rho\sum_x u(x)^2\sum_{i<j}|F_{ij}(x+z)|^2=9m+o(1),\qquad
  \beta E_\rho\sum_x u(x)^2\sum_{i<j}|F^{(N)}_{ij}(x+z)|^2=o_*(1).
  \quad}                                                        \tag{BA36}
\]
这比 BA28 第二行多控制了一份可能与所有 \(b_l(x)\) 共线的颜色。证明不需要任一颜色方向可逆。

记 \(S_c^\square\) 为单位四维格胞的二十四张面价之和除四。取任意 \(n\) 只预定格胞，按 U92，把这些胞的系数由 \(\beta\) 改到 \((1-t)\beta\)，其余不变。用 U2 在 \([(1-t)\beta,\beta]\) 积分，\(0<t\le 1/4\)，有
\[
 \log E_\rho\exp\big(t\beta\sum_{c\ {\rm 选中}}S_c^\square\big)
 \le n[p_L((1-t)\beta)-p_L(\beta)]
 \le n\big[\tfrac92\log(1/(1-t))+Ct/\beta\big].
 \tag{BA37}
\]
把每轴分成长度在 \(l=\lceil\beta^{7/24}\rceil\) 到 \(2l\) 间的区间，记乘积盒为 \(Q\)。对 \(Q+z\) 外扩两层选胞。每张所需面取得四个四分之一的完整权，胞数为 \((1+O(l^{-1}))|Q|\)。取 \(\gamma=\beta^{-1/20}\)，\(t=c\gamma\)，\(c\) 固定充分小。由 Chernoff 和 \(|F|^2\le2(1-c_p)\)，除概率至多 \(C L^4\exp(-c'\beta^{16/15})\) 的场外，全部 \(Q\) 同时有
\[
                 \sum_{x\in Q,i<j}\beta |F_{ij}(x+z)|^2
                                       \le (9+C\gamma)|Q| .
\]
异常场即使乘 BA35 的上确界和 \(\beta\) 仍可略。这里使用了 \(\gamma^2 l^4\ge\beta^{16/15}\)。

在每一只正常盒内把 \(\sum |F|^2\) 只保留在全部所需 \(|F|\le\epsilon\) 处，记为 \(f\)。乘 \(u^2\) 后此截断没有损失。令 \(u_Q\) 为盒内算术平均，则
\[
 \begin{split}
 \beta\sum_Q\sum_{x\in Q} f(x)|u(x)-u_Q|^2
 &\le C\beta\epsilon(l^4/\beta)^{1/2}
                   \sum_Q\Big(\sum_{x\in Q}|u-u_Q|^4\Big)^{1/2}\\
 &\le C\beta\epsilon(l^4/\beta)^{1/2}
                 \sum_{x,i,j}|D_i b_j(x)|^2 .
 \end{split}                                                     \tag{BA38}
\]
第一步用 \(\sum_Q\) 内每一盒的 \(\sum f^2\le C\epsilon^2 |Q|/\beta\)。第二步用四维盒内零均值 Sobolev。可将 \(u-u_Q\) 对各壁作偶延拓，再乘支撑在三倍盒、差分至多 \(C/l\) 的截断，对整格用 [PF54](../physical-force163/README.md)。新增的 \(C l^{-2}\sum_Q |u-u_Q|^2\) 由矩形标量 Poincaré 吸收，模长差至多协变差。BA38 的期望为 \(O(\beta^{-1/12}\log\beta)\)。各盒平均值的费用合计至多 \((9+C\gamma)\sum u^2\)。用平方根三角不等式得到 BA36 第一项的上端。这里若直接把全格最多一张面的上界乘以盒均值误差，就会失去所需幂次。

对下端，BA23 第一行同样适用于系数为 \(u(x)I\) 的有限路。只需 \(\|\nabla u\|\le\|H\|\) 和 BA8，零点可先作光滑逼近。对 \(\sqrt\beta u F\) 与 \(u\,\partial G_N(A_U)g\) 的配对，把 \(g\) 中的力分部。固定偏移的两份面指标都取在 \(x+z\)。落在系数上的导数由 BA36 已证上端给 \(O_N(\beta^{-1/2})\)，落在面虚部上给平坦 \(d_k\)。于是
\[
 \begin{aligned}
 \langle \sqrt\beta u F,\,u\,\partial G_N(A_U)g\rangle
                         &=9m\int rG_N+o(1),\\
 \|u\,\partial G_N(A_U)g\|^2&=9m\int (rG_N)^2+o(1).
 \end{aligned}
\]
系数九来自三色和 \(P\) 的秩三。两式同趋 \(9m\)（相差 \(o_*(1)\)），以平方差得 BA36。因每个面位置在平坦投影上的单色对角积分为 \(1/2\)，逐面也有 \(\beta E_\rho\sum_x u(x)^2|F_{ij}(x+z)|^2=3m/2+o(1)\)。在所读支撑上 \(1-c_p=|F_p|^2/(1+c_p)\)，故同一梯度根律每面价的 \(\beta\) 倍为 \(3m/4+o(1)\)。

### 8.2　联合分布，包括剩余量

现在取一个实方向、\(m=1,\ q=O(1)\)。以 \(u(x)^2\rho(dU)\) 抽取 \((x,U)\)，并沿任意预定有限路把固定偏移处的色搬回 \(x\)，以波浪号标出。记 \(v=b(x)/u(x)\)，\(u=0\) 处按零测集处理。设 \(a\) 是四维无限格上的实中心平稳高斯边场，三色独立，按 §3.2 的中心约定，协方差乘子为 \(P/r\)。这由四维的 \(\int r^{-1}<\infty\) 定义。以下 \(K a,d_k a\) 等表示相应的空间卷积，均取固定有限组偏移上的联合律。

任一子列都有再子列，存在随机单位 \(v\) 与无迹颜色矩阵 \(R=(R_{ij})_{i,j=1}^4\)，二者共同独立于 \(a\)，使
\[
 \boxed{\quad
 \begin{pmatrix}
 v\\ \widetilde g\\ \sqrt\beta\,\widetilde F\\
 \sqrt\beta\,\widetilde E/u(x)\\
 \sqrt\beta\,\widetilde C/u(x)
 \end{pmatrix}
 \ \Longrightarrow\
 \begin{pmatrix}
 v\\ K a\\ d_k a\\
 \mathcal E(v)a+R\\
 \mathcal C(v)a+(R_{ij}-R_{ji})_{i<j}
 \end{pmatrix}.
 \quad}                                                         \tag{BA39}
\]
右边的 \(R\) 在全部固定偏移上是同一个矩阵，每个条目为三维实色。若 BA7 的两份剩余平方都趋零，\(R=0\)。一般只能以 BA22、31 的平方上端控制极限二矩，不能反过来用弱极限排除二矩逃逸。对 \(F\) 已有 BA36 的二矩等式。没有对 \(v\) 与 \(R\) 彼此假定独立。

**证明。** 选 \(N\) 充分慢地随格增长，使 BA22、30、31 的剩余结论同时成立，还让 BA24 中有限近似的两两内积对每个固定前缀成立。可逐个整数 \(N\) 对前 \(N\) 个近似控制误差，再沿对角取。令 \(R_\beta=R_N^E(x)/u(x)\)，由 BA22 二矩有上端。由 BA30 对任一固定偏移，搬回后用同一分母的剩余场与 \(R_\beta\) 之差二矩趋零。BA31 给任一极限的无迹性及 \(C\) 的剩余项。\(v\) 在紧球面，任一固定力窗口按 BA8 二矩有界。

为证明独立性，取任意固定力窗口、任一分量 \(a_0\)，沿对应原边将根色架搬到该边作方向导数，除以 \(\sqrt\beta\) 分部。测试取 \((\widetilde g,v,R_\beta)\) 的有界光滑函数 \(\phi\)，一阶导数有界。移动架散度、力架的导数均有固定路上界，按 BA8 所付为 \(o(1)\)。根密度和 \(v\) 的导数由 \(C\|H\|/\sqrt\beta\) 控制，\(R_\beta\) 的导数至多
\[
 C\beta^{-1/2}\big(\|\nabla R_N^E\|
                         +\|H\|\,\|R_N^E\|\big)=o(1).
\]
这里带 \(u^2\) 分部，一份分母对应一份 \(u\)，导分母时两份分母均被吸收。可先将分母换成 \(\sqrt{u^2+t^2}\)，固定格令 \(t\downarrow0\)。导力给 \(B\) 及同边联络差，在有限路上由小面支撑换成 \(K\)。于是每个联合极限满足
\[
  E[\widetilde g_{a_0}\phi]
         =\sum_j K_{a_0 j} E[\partial_{\widetilde g_j}\phi].
\]
取特征函数并沿频率射线积分，即得条件于 \((v,R)\) 的力窗口是同一中心高斯，协方差为 \(K\) 的相应主块，允许退化。对可数窗口共同取限。可用 \(K a\) 实现这份力，因为 \(K(P/r)K=K\)。

固定 \(N_0\) 时，BA22 中 \(T_{G_{N_0}\mathcal W_{N_0}}(b)g\) 除以 \(u(x)\) 后可在有限窗口用 \(v\) 作系数。逐偏移的 \(b\) 搬回再除以 \(u(x)\) 与 \(v\) 的差二矩至多 \(C_{N_0}\|D b\|^2=o(1)\)，固定窗口的力紧。不同搬运路的误差也依概率趋零。再用 BA24 后的 Cauchy 性使 \(N_0\to\infty\)，得到 \(\mathcal W(v)a\)，因为未截乘子消去纵向。\(F\) 用 BA36，得到 \(d_k a\)。这些替换均在同一根律中，证明 BA39。

**少用输入的版本。** 若从 BA35 删去压强、上确界和具体幂次，只保留 BA4 及 \(q=O(1)\)，把 BA39 中 \(F\) 那一行改为所有 \(\sqrt\beta[\widetilde F_{ij},v_l]\)，极限相应为 \([(d_k a)_{ij},v_l]\)。证明直接用 BA25，有限偏移处换回 \(v_l\) 付 \(C_z\epsilon\sqrt\beta\|D b\|=o(1)\)。给定有两根色不共线的 \(v\)，这些括号足以恢复 \(d_k a\)。若所有色共线，这一论证只固定两个垂直色。BA36 正是额外消去最后一色不确定性的一步。

## 9　四维低频对数排除根上的近降秩

这里不需要 BA35、U2 或 U92。只用 BA4、单位实一形式和 \(\|H\|=O(1)\)。仍按 \(u(x)^2\rho(dU)\) 抽取根。把 \(v\) 看成四行三列的实矩阵，行是四个方向的颜色，\(\sum_i|v_i|^2=1\)，奇异值依次为 \(\sigma_1\ge\sigma_2\ge\sigma_3\)。对每个固定 \(M<\infty\)，
\[
 \boxed{\quad
 \Pr_{\rm 根}\{\sqrt\beta\,\sigma_3(v)\le M\}\longrightarrow0,\qquad
 \sup_{\lambda\in\mathbb R^4,\ |\lambda|=1}
   \Pr_{\rm 根}\{\sqrt\beta\,|\lambda^\top v|\le M\}\longrightarrow0 .
 \quad}                                                         \tag{BA40}
\]
第一项允许逐场取最小色方向。第二项中的四维轴组合要在抽根前选定，不能取场上的左零空间。没有推出 \(\sigma_3\) 自身有固定正下端。一个应用是
\(\beta\|\sum_i\lambda_i b_i\|^2\to\infty\)，对这些 \(\lambda\) 一致。虽然 BA6 中 \(A(b)\) 允许趋近二，\(\|\sum_i b_i\|^2\) 不能只有 \(O(\beta^{-1})\)。

### 9.1　带相位的局部分部

给一份预定的有限支撑实边场 \(z\)（坐标相对根），把各色从根沿预定路送到对应边起点，按右架作配置方向导数 \(X_z\)。令 \(G_z\) 为同一方向的 \(\sqrt\beta Z_S\) 读数。因 BA32，
\[
 X_z v=P_v^\perp L(v)z+o_{L^2({\rm 根})}(1),\qquad
 P_v^\perp=I-vv^\top\ \text{按十二维向量理解}.
 \tag{BA41}
\]
这里 \(L(v)\) 输出只取根的四行，其输入核为 BA32 的全部偏移，另在同边 \(i\) 添加 \(-B_i/2\)。确实对 \(b_i\) 取普通右架导数要在协变导数上加 \([z_i,b_i]/2\)，对归一化再作十二维正交投影。除以 \(u(x)\) 的平方由根密度吸收。对每一个固定 \(z\)，\(X_z v\) 二矩有界。令 \(\widehat L(v;k)\) 为这四个输出行按输入偏移的起点乘子。对单位四向量 \(n\)，当 \(\xi\downarrow0\) 时，
\[
 \widehat L(v;\xi n)=-\frac{\mathrm i}{\xi} M_v(n)+O(1),\qquad
 (M_v(n)z)_i=n_i\sum_j [v_j,z_j]+[v_i,\sum_j n_jz_j]
                                  -[\sum_j n_jv_j,z_i].
 \tag{BA42}
\]
这里右边 \(z\) 是单一波数的四个输入色。起点相位和同边联络都只影响 \(O(1)\)。\(n\mapsto M_v(n)\) 连续，且主项对轴正交变换协变。

考虑有限维实读数 \(W_\beta\)，其大小不一定紧。允许附带紧值标记 \(V_\beta\)，其中含 \(v\)。只要对每个固定的 \(z\) 有
\[
 \beta^{-1/2}X_z V_\beta\to0\ \text{于根律 }L^1,\qquad
 \beta^{-1/2}X_z W_\beta
       =T(V_\beta)L(v)z+o_{L^1({\rm 根})}(1)
              \quad\text{在 }|W_\beta|\le C\text{ 上},               \tag{BA43}
\]
其中 \(T\) 为连续矩阵，便有如下检验。取联合极限中 \(W\) 有限的部分，先把 \(W_\beta\) 的空间作一点紧化，再只读有限坐标。可对 \(V_\beta,W_\beta\) 以及可数个有限有理 \(z\) 的 \(G_z\) 同时取限，后者按 BA8 紧。若在该部分几乎处处存在 \(n\) 使 \(T(V)M_v(n)\ne0\)，则这部分质量必为零。

为证，以 \(G_z\)、标记、\(W_\beta\) 的光滑测试在 \(\beta^{-1/2}X_z\) 方向分部，先令测试对 \(W_\beta\) 有紧支撑。密度、移动色架和 \(G_z\) 的求导同 BA39，力导数给
\[
                 s_z^2=(z,Kz)=\int\widehat z^* K\widehat z .
\]
对 \(W_\beta\) 用 BA43。若标记只在局部坐标光滑，可先用后述截断。转到极限后，在有限部分上条件于 \(V\)。对 \(W\) 的紧支撑截断可再撤掉，截断导数为 \(O(1/R)\)，力有一阶矩。记 \(\phi(t,\theta)=E[e^{\mathrm i tG_z+\mathrm i\theta\cdot W}\mid V]\)，则
\[
 \partial_t\phi=-(t s_z^2+\theta^\top T(V)L(v)z)\phi,\qquad
 |\phi(0,\theta)|\le
   \exp\left(-\frac{|\theta^\top T(V)L(v)z|^2}{2s_z^2}\right).
 \tag{BA44}
\]
第二式由 \(|\phi|\le1\) 对 \(t\) 优化得出。若 \(s_z=0\) 而分子非零，右端为零。可以先对可数稠密测试取同一满测集，再按连续性延伸。

若第 \(a\) 行的 \(T(V)M_v(n)\) 非零，它在一片开球面上也非零。取 \(\theta=e_a/j,\ j=1,2,\ldots\)。BA42 给
\[
  \int\frac{|\theta^\top T(V)\widehat L(v;k)|^2}{r}\,dk=\infty .
\]
发散项为四维的 \(\int_0^\eta d\xi/\xi\)。又 \(s_z^2\le\int r|\widehat z|^2\)，故 BA44 的指数中比值的上确界为无穷。确实若有界，有限实路在带权 \(L^2(r\,dk)\) 稠密，Riesz 表示即给该积分有限。起点相位可作酉变换，实路对应共轭对称的频率函数。取有理有限路不改变上确界。于是 \(\phi(0,e_a/j)=0\) 对所有 \(j\) 成立，与条件特征函数在零点连续矛盾。这个论证也适用于沿子列收敛的预定光滑读数族，条件是 BA43 的限制和极限矩阵相同。

### 9.2　从外积二阶推进到第三奇异值

记 \(Q_k(v)=\wedge^k v\)，取所有 \(k\) 阶子式，范数为这些子式平方和开根。首先用 \(W_\beta=\sqrt\beta Q_2(v)\)，标记只取 \(v\)，\(T=dQ_2(v)P_v^\perp\)。BA41 给 BA43。有限部分上 \(v=\xi\otimes c\)，\(|\xi|=|c|=1\)。取 \(n\perp \xi\)，输入色 \(z_j=\xi_j e\)，\(e\perp c\) 为单位向量。BA42 得 \(M_v(n)z=n\otimes[c,e]\)，与 \(v\) 正交，\(dQ_2(v)\) 在此方向非零。于是
\[
              \sqrt\beta\,|Q_2(v)|\ \longrightarrow\infty
                      \qquad\text{依根概率}.                      \tag{BA45}
\]
第二个应用取 \(W_\beta=\sqrt\beta\,\lambda^\top v\)，对预定单位 \(\lambda\) 先取收敛子列。在有限部分有 \(\lambda^\top v=0\)，故 \(P_v^\perp\) 不影响该读数的导数。取 \(n=\lambda\)，得到 \(\lambda^\top M_v(\lambda)z=\sum_j[v_j,z_j]\)，作为线性映射非零。这证明 BA40 第二行的统一版本。

最后置 \(A_2=|Q_2(v)|\)，取标记 \((v,U)\)，\(U=Q_2(v)/A_2\)，读数
\[
                         W_\beta=\sqrt\beta\, Q_3(v)/A_2 .
\]
为给零点严格定义，在两处分母用光滑的正截断，\(A_2\ge2/\sqrt\beta\) 时等于 \(A_2\)，在其下至少 \(1/\sqrt\beta\)，作为 \(Q_2\) 的函数一阶导数一致有界。由 BA45，截断生效的根概率趋零。标记的缩放导数至多
\[
 C\min(1,1/(\sqrt\beta A_2))|X_z v|+C\beta^{-1/2}|X_z v|
\]
（在零点取第一因子为一），其根律 \(L^1\) 趋零。对 \(W_\beta\) 微分，导分母的项在 \(|W_\beta|\le C\) 上同样消失。导分子的项为 \(T(v,U)L(v)z+o_{L^1}(1)\)，其中 \(T\) 先投 \(P_v^\perp\)，再把输入矩阵按三阶行列式的余子式展开与 \(U\) 配对。因为每个二阶余子式正是 \(Q_2\) 的一个带符号条目，这是连续双线性运算，也给出截断区内的统一上端。

在 \(W\) 有限部分，\(|Q_3|/A_2\) 介于 \(\sigma_3/\sqrt3\) 和 \(\sigma_3\) 之间，且 \(A_2\asymp\sigma_2\)，因 \(\sigma_1\ge1/\sqrt3\)。故 \(\sigma_3/\sigma_2\to0\) 于该部分的概率意义下。这可以先限 \(|W_\beta|\le C\)，再用 BA45。由奇异值分解和紧性，极限里可选正交轴 \(\xi_1,\xi_2,\xi_3\) 及正交色 \(c_1,c_2\) 使
\[
 v=\sigma_1\xi_1\otimes c_1+\sigma_2\xi_2\otimes c_2,\qquad
 U=(\xi_1\wedge\xi_2)\otimes(c_1\wedge c_2).
\]
即使极限 \(\sigma_2=0\)，标记 \(U\) 仍保留这两张平面。取 \(n=\xi_3,\ z=\xi_1\otimes c_2\)，则 \(M_v(n)z=\sigma_1\xi_3\otimes[c_1,c_2]\)。十二维投影保持该向量，和 \(U\) 的余子式配对非零。因此 BA44 排除整个有限部分，给 BA40 第一项。这里没有依场选择试验前的输入。BA44 先对所有有理有限路同时成立，最后才在极限系数上检验映射是否为零。

### 9.3　SU3 上可再放大一个对数

保留单位实方向与 \(\|H\|=O(1)\)，另取
\[
 R,L\ge\beta^{1/4},\qquad
 \epsilon\le C\beta^{-1/10},\qquad
 \sqrt{\beta\mathfrak h(b)}+\|\delta b\|\le C\beta^{-1/20}.
\]
这是 [SU3](../physical-screen165/README.md) 取 \(\eta=\sqrt{\epsilon_m}\) 的较宽上端。则对任意 \(t_\beta=o(\sqrt{\log\beta/\beta})\)，
\[
 \boxed{\quad
 \Pr_{\rm 根}\{\sigma_3(v)\le t_\beta\}
  +\sup_{|\lambda|=1}\Pr_{\rm 根}\{|\lambda^\top v|\le t_\beta\}
                         \longrightarrow0 .
 \quad}                                                         \tag{BA46}
\]
特别地 \(\liminf(\beta/\log\beta)E_{\rm 根}\sigma_3^2>0\)，且
\(\liminf(\beta/\log\beta)\inf_{|\lambda|=1}\|\sum_i\lambda_i b_i\|^2>0\)。否则沿反例子列取二矩与 \(\log\beta/\beta\) 的几何平均作阈值平方，Markov 即给矛盾。没有假定 \(q=O(1)\) 或 BA35。

**先定量化 BA32。** 写 \(\lambda_0=\beta^{-1/20},\ p=\lfloor\beta^{1/1000}\rfloor\)。这里小写 \(p\) 是核的截断数。§3 开头的估计给 \(\|D b\|\le C\lambda_0\)，BA15、16 的 \(o(1)\) 均可用 \(C\lambda_0\)。取 \(T=T_{\mathcal H_p}(b)\) 和 \(W=H-T\)。有
\[
  \|T\|\le C,\qquad \|\nabla T\|\le C p,\qquad
  \|T-T^\top\|\le C p^2\lambda_0,
\]
\[
 \|BT+TB+\mathcal B(b)\|\le C(p^{-3/2}+p^2\lambda_0),\qquad
 \|W d_0\|\le C(p^{-1}+p^2\lambda_0).
 \tag{BA47}
\]
具体实现取每一偏移一条最短坐标路。核支撑在 \(C p\) 内，按每个 \(B_i\) 的 Fourier 系数，其平方和由 \(\int C/r\) 统一控制。每次对路径求导付至多 \(C p\)，对每个偏移的同一 \(B_i\) 求导后仍按系数平方和计。转置或乘一个固定路矩阵后，比较两路用至多 \(C p^2\) 张面，邻点的 \(b_i\) 换回输出起点用 \(C p\|D b\|\)。每个输出输入对只叠加有界个偏移，因为所乘的 \(B\) 和 \(d_0\) 有固定带宽。因此以上替换的总范数误差至多 \(C(p^2\epsilon+p\lambda_0)\)。余下两份平坦差为 \((1-r/16)^p\dot K\) 和常符号倍的 \((1-r/16)^p t\)，分别用 \(|\dot K|\le C\sqrt r |v|\)、\(|t|\le C|v|\) 作四维积分。这里未对 \(p\) 个原场乘子逐次取近似。

在 BA16 中与 \(\bar H-T\) 配对。首项交叉用 \(\beta^{-1/2}\|\nabla\bar H\|\le C\) 和 \(Cp/\sqrt\beta\)，作用项用 BA47。把 \(\bar H\) 换回 \(H\) 付 \(C\lambda_0\)，转置误差至多 \(C p^2\lambda_0\)。由 BA30 第一段相同的支撑估计，直接得到
\[
 \|\partial W\|^2\le C(p^{-3/2}+p^2\lambda_0),\qquad
 \|D W\|^2\le C p^{-3/2}.
\]
第二式用 BA47 的 \(Wd_0\)、近对称和 BA11。按 BA32 的盒平均取 \(l=\lfloor p^{1/4}\rfloor\)，每一偏移的差平方至多 \(C/p\)。又 \(\int r^{-1}(1-r/16)^{2p}\le C/p\)，故对距离不超过 \(p\) 的全部偏移，BA32 右端可取 \(C/p\)，逐偏移一致。由此对支撑在半径 \(p\) 内的有限路 \(z\)，选同一批最短路，
\[
    \|X_zv-P_v^\perp L(v)z\|_{L^2({\rm 根})}
                              \le C p^{-1/2}\|z\|_{\ell^1}.
 \tag{BA48}
\]

**有界方差且读数增长的方向。** 取任意 \(N\to\infty,\ N\le p^{1/10}\)。令 \(e_{j,c}\) 表示 \(j\) 向边的第 \(c\) 根单位色。在起点 Fourier 坐标取四十八个实路
\[
  \widehat z(k)=
       \frac{\mathrm i\sin k_\ell\, G_N(r)^2}{\sqrt{\log N}} e_{j,c},
        \qquad 1\le\ell,j\le4,\quad 1\le c\le3 .
\]
它们只读半径 \(2N+1\)，且 \(\|z\|_{\ell^1}\le C N^2\)，因为 \(1-r/16\) 是懒随机游走的特征函数。由 BA42、48，
\[
 \begin{split}
  (\log N)^{-1/2}X_zv
      &=\frac1{64\pi^2}P_v^\perp M_v(e_\ell)e_{j,c}
                                   +o_{L^2({\rm 根})}(1),\\
  s_z^2 &\longrightarrow
        \frac1{16\pi^2}\left(\frac14-\frac{1+2\mathbf1_{\ell=j}}{24}\right).
 \end{split}                                                     \tag{BA49}
\]
确实第一式的积分主项为 \(M_v(n)n_\ell\)，第二式为 \(n_\ell^2(1-n_j^2)\)，都再乘 \(1/|k|^4\) 及 \(1/\log N\)。\(n=k/|k|\)，在三球上 \(E n_i n_j=\mathbf1_{i=j}/4,\ E n_\ell^2 n_j^2=(1+2\mathbf1_{\ell=j})/24\)。径向 \(\int_{N^{-1/2}}^1 d\xi/\xi=\frac12\log N\)。把 \(rG_N\) 的二次或四次幂换成该下截断只差 \(O(1)\) 的未归一径向积分，内侧用 \(rG_N\le Nr/16\)，外侧用 \(1-rG_N\le e^{-Nr/16}\)。起点相位、格色散与 BA42 的有界余项同样只差 \(O(1)\)。BA48 的误差为 \(O(p^{-1/2}N^2)=o(1)\)。

仍可在这一批增长的路上作 BA44 的分部。为避免将固定路误差直接放大，记 \(X_z\) 包括路径搬运，则
\[
 |\operatorname{div}X_z|\le C N\|z\|_1,\qquad
 |\beta^{-1/2} X_z G_z-s_z^2|\le C N^2\epsilon\|z\|_1^2
                       \quad(u(x)>0).
\]
两路闭合只需 \(CN^2\) 张小面。导数落到路上或带来同边联络时有一份力，近根逐边至多 \(C\epsilon\)。\(X_z u\) 在 \(E_\rho\sum_x\) 下的二范至多 \(C\|z\|_1\)，由 \(\|H\|=O(1)\)。因此以 \(G_z\) 自身作测试，得
\[
  E_{\rm 根}|G_z|^2
  \le s_z^2+C N^6\epsilon+C\beta^{-1/2}N^3\|G_z\|_{L^2({\rm 根})}.
\]
这给一致二矩，且上述两个分部误差都消失。联合取限只需有限个这样的 \(G_z\)。

**两次选择放大率。** 记 \(w_N=\sqrt{\log N/\beta}\)。对第一份读数 \(W_\beta=Q_2(v)/w_N\)，BA49 给 BA44 的版本，其中系数 \(T(V)L(v)z\) 换成
\((64\pi^2)^{-1}dQ_2(v)P_v^\perp M_v(e_\ell)e_{j,c}\)。
在 \(W\) 有限部分，§9.2 的秩一检验保证至少一份路、一个输出坐标的系数非零，因为 \(M_v(n)z\) 是 \(n,z\) 的双线性式。BA44 使该坐标的条件特征函数模至多 \(e^{-c(V)t^2}\)，其中 \(c(V)>0\)，故该坐标无原子。因而对任何 \(d_\beta=o(w_N)\)，\(\Pr_{\rm 根}(A_2\le d_\beta)\to0\)。只需在紧化后对零点应用弱极限上界。预定轴组合的证明相同。取 \(N=\lfloor p^{1/10}\rfloor\)，则 \(w_N\asymp\sqrt{\log\beta/\beta}\)。

为读第三奇异值，再选较小的 \(N'\to\infty\)，使 \(t_\beta=o(w_{N'}),\ w_{N'}=o(w_N)\)。例如以 \(w_N\) 和 \(\max(t_\beta,\beta^{-1/2})\) 的几何平均作 \(w_{N'}\) 的目标，再取整数。刚证的第一步保证 \(A_2/w_{N'}\to\infty\) 依概率。重做 §9.2 最后一段，将截断尺度从 \(1/\sqrt\beta\) 换为 \(w_{N'}\)，读数改成 \(Q_3/(w_{N'} A_2)\)。BA49 使标记缩放导数的上端变为常数乘
\(\min(1,w_{N'}/A_2)|X_z v|/\sqrt{\log N'}\) 加趋零项，仍在 \(L^1\) 消失。有限部分上两平面检验使一份条件特征函数有高斯上端，零点无原子。用 \(t_\beta/w_{N'}\to0\) 即证 BA46。这里第二次选 \(N'\) 是为了避免把 \(A_2\) 在第一尺度直接视为远离零。

### 9.4　同一对数尺度的显式小球

在 BA46 的假设下取 \(w=\frac1{100}\sqrt{\log\beta/\beta}\)。对任一固定 \(s\ge0\)，有
\[
 \boxed{\begin{aligned}
 \limsup_{\rm 原列}\Pr_{\rm 根}(\sigma_3(v)\le s w)&\le1-e^{-8\pi^2s^2},\\
 \limsup_{\rm 原列}\sup_{|\lambda|=1}
                 \Pr_{\rm 根}(|\lambda^\top v|\le s w)&\le1-e^{-8\pi^2s^2},\\
 \liminf_{\rm 原列} w^{-2}E_{\rm 根}\sigma_3(v)^2&\ge1/(8\pi^2),\\
 \liminf_{\rm 原列} w^{-2}\inf_{|\lambda|=1}
                      \|\textstyle\sum_i\lambda_i b_i\|^2&\ge1/(4\pi^2).
 \end{aligned}}                                                   \tag{BA50}
\]
这里的一百分之一只来自 BA47–49 对核长的保守选取。下面联合使用四十八条路。除了给出常数，此法也处理了 \(\sigma_2,\sigma_3\) 同时在 \(w\) 尺度的情形。

**联合分部。** 取 \(N=\lfloor p^{1/10}\rfloor\)，则 \(w_N/w\to1\)。把四十八维输入写成带颜色的四阶方阵 \(Z=(Z_{\ell j})\)。令 \(G\) 为 BA49 的四十八个力读数，\(\kappa=1/(64\pi^2)\)。将 BA49 的方差式极化，得到限制协方差 \(\Sigma\) 和归一化前的方向响应
\[
 \begin{split}
  (\Sigma Z)_{\ell j}
    &=\tfrac{\kappa}{6}(5Z_{\ell j}-Z_{j\ell}
                                      -\delta_{\ell j}\operatorname{tr} Z),\\
  \mathscr M_v(Z)_i
    &=\sum_j [v_j,Z_{ij}-Z_{ji}]+[v_i,\operatorname{tr}Z].
 \end{split}                                                       \tag{BA51}
\]
第一式逐色作用，是 \(4\kappa E_n|P_n Z^\top n|^2\) 的二次型，\(P_n=I-nn^\top\)。第二式是 BA42 对 \(\ell,j\) 求和。对轴反对称、对称无迹和纯迹三个空间，\(\Sigma\) 的特征值依次为 \(\kappa,2\kappa/3,0\)。交叉分部的有限路误差由 BA49 后的估计对两条路相加得到。

考虑紧标记 \(V\) 条件下读数 \(W\) 有限的极限部分。假设沿上述方向的 \(\beta^{-1/2}X_z\) 对 \(V\) 导数消失，对 \(W\) 的导数在紧支撑测试下给 \(\kappa D(V)Z\)。以下三个应用的 \(D\) 都只作用于反对称部分。对联合特征函数按 BA44 作分部得到
\[
 \nabla_t\phi(t,\theta)=-(\Sigma t+\kappa D^\top\theta)\phi(t,\theta),
 \qquad
          G\sim N(0,\Sigma),\qquad
          W=D G+W_0,\quad W_0\ \text{与 }G\text{ 条件独立}.
 \tag{BA52}
\]
确实 \(\phi(t,\theta)=\exp(-t^\top\Sigma t/2-\kappa t^\top D^\top\theta)\phi(0,\theta)\)。在 \(W-DG\) 的联合特征函数中将 \(t\) 改为 \(t-D^\top\theta\)，用 \(\Sigma D^\top=\kappa D^\top\) 即见分解。条件协方差为 \(\kappa D D^\top\)。下文的概率界对任一平移 \(W_0\) 一致。所有有限部分先按子概率测度取限再归一。截断读数时同 BA44，只需按 \(G\) 的统一二矩撤掉力测试的截断。

**预定轴。** 取 \(W=\lambda^\top v/w\)，允许先取 \(\lambda\) 收敛子列，标记为 \(v\)。有限部分上 \(\lambda^\top v=0\)，归一化投影和 \(\mathscr M_v\) 的纯迹项均被消掉。故 \(D Z=\lambda^\top \mathscr M_v(Z)\)。转轴令 \(\lambda=e_1\)，有
\[
                 \kappa D D^\top=8\kappa (I_3-v^\top v).
\]
这是因为 \(Z_{1j}-Z_{j1}\) 的两个输入正交，\(\operatorname{ad}_c\operatorname{ad}_c^\top=4(|c|^2 I_3-cc^\top)\)。最大两个特征值至少 \(4\kappa\)，三者之和为 \(16\kappa\)。投到前两轴还可拆出独立的 \(N(0,4\kappa I_2)\)，任意平移后半径 \(s\) 圆盘的概率至多 \(1-e^{-s^2/(8\kappa)}\)。最后一项由高斯密度的同心圆盘分层积分即得。该概率上端即 BA50 的第二式。有限部分若质量小于一，归一化二矩下极限为无穷。否则用 BA52 取迹和二矩下半连续得末式。

**两阶子式有界的部分。** 同时紧化 \(W_2=Q_2(v)/w\) 和
\(W_3=Q_3(v)/(w A_2)\)，后者的分母 \(A_2\) 在 \(2w\) 以下照 §9.2 光滑截断，另保留用同一截断的 \(U\)。在 \(W_2\) 有限的部分只读 \(W_2\)，标记为 \(v\)。此处 \(v=\xi\otimes c\) 秩一。\(W_2\) 落在
\[
              (\xi\wedge\xi^\perp)\otimes(c\wedge c^\perp)
                   \simeq \mathbb R^{3\times 2}.
\]
从奇异值分解可见，\(\sigma_2=O(w)\) 时第三个子式奇异值 \(\sigma_2\sigma_3/w\) 消失，前两个为 \(\sigma_1\sigma_2/w,\sigma_1\sigma_3/w\)。这些断言可先在任意固定的 \(|W_2|\le C\) 上用紧性验证。故小球事件在极限里要求三乘二矩阵的较小奇异值至多 \(s\)。

在这六维空间，\(D=dQ_2(v)P_v^\perp\mathscr M_v\)。取 \(\xi=e_1\)，行 \(i=2,3,4\) 的输入给 \(c\wedge[c,Z_{i1}-Z_{1i}]\)，纯迹项为零，三个输入对互不相交。由此 \(\kappa D D^\top=8\kappa I_6\)。由 BA52，条件在任一平移上需估计三乘二实矩阵 \(Y=M+\sqrt{8\kappa}\,\mathcal N\)，\(\mathcal N\) 是六个独立标准高斯。下面给出正好适合这个维数的界
\[
              \Pr\{s_{\min}(Y)>s\}\ \ge\ e^{-s^2/(8\kappa)}.
 \tag{BA53}
\]
令 \(J=Y^\top Y\)。Lebesgue 体积在 \(Y=Q\sqrt J\) 下是 \(dJ\) 乘正交二标架 \(Q\) 的均匀概率再乘常数。直接验证可写两列为 \(r u,\ t u+h z\)，\(r,h>0\)，\(u,z\) 正交单位。三份径向变量的权重为 \(r^2 h\,dr\,dt\,dh\)，而 \((r^2,rt,t^2+h^2)\) 的 Jacobian 是 \(4r^2h\)。标架再右乘只依 \(J\) 的正交阵不变。因而 \(J\) 在正定锥上的密度正比于
\[
       e^{-\operatorname{tr}J/(16\kappa)}
            \int\exp(\langle M\sqrt J,Q\rangle/(8\kappa))\,dQ .
\]
积分因子在 \(J\mapsto J+s^2I_2\) 下不减。确实 \(M J M^\top\) 在此变化下半正定增加，故 \(M\sqrt J\) 的各奇异值不减。由标架左右正交对称与独立翻转两列，积分是两个 \(\cosh\) 因子乘积的平均，参数分别为相应奇异值乘 \(Q_{11},Q_{22}\) 再除以 \(8\kappa\)。于是把正定锥平移 \(s^2I_2\) 只需保留指数中的 \(e^{-s^2/(8\kappa)}\)，证明 BA53。\(M=0\) 时为等式。

**两阶子式逃逸的部分。** 只读 \(|W_2|=\infty,\ W_3\) 有限的部分，标记为 \((v,U)\)。为使 BA52 在这一部分成立，先乘 \(\psi(|W_2|/R_0)\)，其中光滑 \(\psi\) 在 \([0,1]\) 上为零，在 \([2,\infty)\) 上为一。保持 \(W_3\) 的测试有固定紧支撑，先取极限再令 \(R_0\to\infty\)。BA49 给该截断导数的 \(L^1\) 代价为 \(O(1/R_0)\)。在截断非零处 \(A_2\ge R_0w\)，导 \(U\) 和导 \(W_3\) 的分母同样只花 \(O(1/R_0)\)，与 §9.2 的估计相同。这就得到 BA52。此处小球事件要求 \(|W_3|\le s\)，且 \(\sigma_3/\sigma_2\to0\)，故保留 §9.2 的两张平面。

在这两张平面的正交基下，令前两轴和前两色分别为主轴、主色。\(D\) 先作 \(P_v^\perp\mathscr M_v\)，再与 \(U\) 作余子式配对。所读的是第 \(i=3,4\) 行的第三色，输出符号由外积次序决定。每行取
\[
        \left\langle c_3,\sum_{j=1,2}
               \sigma_j[c_j,Z_{ij}-Z_{ji}]\right\rangle .
\]
故 \(\kappa D D^\top=8\kappa I_2\) 在所读二维上成立，用了 \(\sigma_1^2+\sigma_2^2=1\)。平移后的圆盘概率至多 \(1-e^{-s^2/(16\kappa)}\)，足够得到 BA50。

严格合并时，沿取上极限的子列再带上小球事件的指示量共同取限。在 \(W_2\) 有限的部分若指示量为一，则必有较小奇异值至多 \(s\)。在 \(W_2\) 无限的部分若指示量为一，则 \(|W_3|\le s\)。这由上述确定性的奇异值关系对收敛序列成立。两份质量之和至多一，故 BA53 和圆盘界给 BA50 第一式。对补事件以 \(2s\,ds\) 积分并用 Fatou 得第三式。这里没有把任何弱极限二矩上端当成一致可积性。

### 9.5　用稍大的小作用窗去掉 Hessian 上界

在 BA46 的幂次及 BA4 下，允许 \(\|H\|\to\infty\)。补充一条确定性支撑条件，取 \(r'=\lceil\beta^{3/16}\rceil\)，固定 \(a_0>0\) 充分小，
\[
       b_i(x)\ne0\quad\Longrightarrow\quad
       \sum_{|y-x|_\infty\le r',\,k<l}(1-c_{kl}(y))\le a_0 .
 \tag{BA54}
\]
则 **BA32 的绝对误差结论、BA40、46、50 全部成立**，且有
\[
       q\le C\beta/(r')^2=O(\beta^{5/8}),\qquad
       \|D b\|\le C/r' .
 \tag{BA55}
\]
这里不对 \(q\) 先加界，不需 BA35。BA54 由 [SU20a](../physical-screen165/README.md) 在同一批方向上取得，此处 \(r'\) 即该处 \(r_+\)，缩一格也可取相同结论。具体地在原 \(r=\lceil\beta^{1/6}\rceil\) 锚外再加一套间距 \(r'\) 的锚，只多用同型的 \(A_z\) 截断，取阈值至多 \(a_0/2\)。两套锚分别有界重叠。任一根幸存时，最近的第二套锚的内窗覆盖 BA54 的盒。对布局平均后有一套幸存就够。SU10 的第二套代价为 \(C((r')^4s^2+(r')^{-2})\le C\beta^{-1/4}\log^2\beta\)，这里 \(s=\log\beta/\sqrt\beta\)。SU16 中用 \((r')^4\log\beta=o(\beta)\)，分档互斥不变。SU18 的相应项换成 \(C\beta^{-5/4}\log^2\beta\)，SU19 换成 \(CR\beta^{-5/8}\log\beta=o(1)\)，因为 \(R\le\beta^{29/48}\)。两项仍小于该处余量，SU24 保持。原较小的锚继续给逐面上端。

**先取总量的粗上界。** BA7 还原单位形式给 \(\beta\|D b\|^2\le C q\)。由 BA13 的未归一版本及 WF21，
\[
 q\le C+C\beta E_\rho\sum_{p,e\in p}|F_p|\,|b_e|^2 .
\]
把格分成边长介于 \(r'/16\) 与 \(r'/8\) 的盒。若盒内有活跃分量，盒上及一层外扩的 \(\sum|F|^2\) 至多 \(2a_0\)。在该盒对 \(|b|\) 使用 BA38 的四维 Sobolev，不减均值时另付 \(C(r')^{-2}\sum |b|^2\)。按 \(2,4,4\) 作 Hölder 再合并盒，得
\[
       q\le C+C\sqrt{a_0}\big(q+\beta/(r')^2\big).
\]
选 \(a_0\) 足够小，得到 BA55。此后略去整数取整的有界误差。

**局部矩阵能量。** 写 \(\lambda_0=\beta^{-1/20},\ p=\lfloor\beta^{1/1000}\rfloor,\ T=T_{\mathcal H_p}(b),\ W=H-T,\ \bar W=\bar H-T\)。这里 \(\bar W\) 仅在本段指平滑后的矩阵余项。BA15 中误差仍为 \(O(\lambda_0)\)。BA16 的方程误差也为 \(O(\lambda_0)\)，因原先的曲率项至多 \(C\beta^{-1}\|H\|\)，BA8 的力项至多 \(C(\beta^{-1/2}+\beta^{-1}\|H\|)\)。先不用 BA16 末项。BA47 的各式仍成立，惟导数改为
\(\|\nabla T\|\le Cp(1+\|H\|)\)。这是因为 BA47 在近似转置和乘法时只付 \(\|D b\|\) 与小面上端，且 BA17 精确。写
\[
      \mathcal L W=B W+W B,\qquad
      e_p=\mathcal L T+\mathcal B(b).
\]
故 \(\|e_p\|\le C(p^{-3/2}+p^2\lambda_0)\)，且 \(e_p\) 仅在两指标起点距离至多 \(C p\) 处出现。由 BA47、BA17 和 \(\|H-H^\top\|\le C\lambda_0\)，\(W\) 在输出、输入两个指标上的空间散度之和的范数上端为 \(C(p^{-1}+p^2\lambda_0)\)，这里对输入用全转置。

记两起点差的最短坐标向量为 \(z\)，\(d=|z|\)。取
\[
       \alpha=7/4,\quad h(z)=(C_0^2+d^2)^{1/2},\qquad
       f(z)=h(z)^{-\alpha}\chi(z/R')^2,\quad R'=r'/16 .
\]
其中 \(C_0\) 为充分大的固定数，\(\chi\) 为光滑非负径向截断，单位球内为一，二倍球外为零。令 \(A_0\) 为无连接的正格 Laplace。则
\[
 A_0 f\ge c\,\mathbf1_{d\le R'}h^{-\alpha-2}-C(R')^{-\alpha-2},
 \quad
 |\Delta_i f|\le C h^{-\alpha-1},\quad
 |\Delta_i\sqrt f|\le C h^{-\alpha/2-1}.
 \tag{BA56}
\]
这里 \(\Delta_i\) 为单步差。连续的 \(-\Delta h^{-\alpha}\) 等于
\(\alpha(4 C_0^2+(2-\alpha)d^2)h^{-\alpha-4}\)，四阶差分余项至多 \(C h^{-\alpha-4}\)，选择 \(C_0\) 即得。截断环带的全部二阶项都是 \(O((R')^{-\alpha-2})\)。

以下对矩阵和其全转置均作空间差，分别叫输出差和输入差。内积对全部矩阵标号求和并取原律。记
\[
 \mathcal E=\|\mathbf1_{d\le R'} h^{-(\alpha+2)/2}W\|^2
    +\sum_{\rm 输入、输出}\sum_i
                  \|\sqrt{(f+f_{\rm 邻})/2}\ D_i W\|^2 ,
 \qquad \mathcal T=(R')^{-\alpha-2}(1+\|H\|^2).
\]
有加权下端
\[
      \langle f W,\mathcal L W\rangle
       \ge c\mathcal E-C\mathcal T-C(p^{-1}+p^2\lambda_0)^2.
 \tag{BA57}
\]
分三步验证。

1. 对两指标各用空间恒等式 \(B=A_U-D\delta+\mathcal R\)，其中 \(A_U\) 逐轴作用。余项 \(\mathcal R\) 是近邻矩阵，每块至多 \(C\sum_{p\ {\rm 相邻}}|F_p|\) 在所用支撑处成立。确实 BA11 的算子版给交换子项，WF21 极化给括号项，\(C_U-\partial\) 的系数由 BA9 给出，半迹与一的差也由 \(|F|\) 控制。所有触及的场只需离输出根不超过 \(2R'+O(1)\)。\(W\) 的输出根有 BA54 和逐面小支撑，因导数输出保持支撑，\(T\) 的输出只乘同根 \(b\)。
2. 对 \(A_U\) 用精确乘积式。每条格步给 \((f+f_{\rm 邻})|D_i W|^2/2\)，再给 \(\langle W,(A_0 f) W\rangle/2\) 的相应方向项。BA56 给这两份正部分至少 \(c\mathcal E-C\mathcal T\)。对散度项先分部，\(\|\delta(fW)\|\le C(\|\delta W\|+\sqrt{\mathcal E+\mathcal T})\)。这是把后向差落在 \(f\) 上并用 BA56，环带用 \(\mathcal T\)。故两份散度均可用任意小固定倍 \(\mathcal E\)、\(C\mathcal T\) 和 BA57 的末项支付。
3. 对 \(\mathcal R\) 用 \(2|X||Y|\le |X|^2+|Y|^2\) 及相邻权 \(f(z')\le 2f(z)+C h^{-\alpha-2}\)（只在 \(d\le2R'+O(1)\) 内涉及）。后一误差乘逐面小量至多 \(C\epsilon(\mathcal E+\mathcal T)\)。对于剩下的 \(\sum |F| f|W|^2\)，固定另一个指标。若在该支撑内有任一非零块，输出根的 \(r'\) 盒就覆盖这一整个求和球及有限层邻居，故所用 \(\sum |F|^2\le C a_0\)。这对固定输入、固定输出两种情形都成立。在活动的一个空间指标上对零延拓的 \(\sqrt f\,|W|\) 用 PF54，按 \(2,4,4\) 估计。模长差至多协变差，BA56 控制落在 \(\sqrt f\) 上的差，得总上端 \(C\sqrt{a_0}(\mathcal E+\mathcal T)\)。取 \(a_0\) 足够小可吸收。

**用微分方程付掉正部分。** BA16 与 \(f\bar W\) 配对。因 \(f\) 不随配置变动，分部的粗 Laplace 项下端为
\(-C\beta^{-1}\|\nabla T\|^2\)，这是对 \(\nabla\bar W\) 完成平方。对其余各项将 \(\bar W\) 换成 \(W\)。\(\mathcal L\) 有固定有限带宽且块范数一致有界，距离移动有限步时权仍至多 \(C h^{-\alpha}\)。因此 \(\|fW\|+\|f\mathcal L W\|\le C(R')^{(2-\alpha)/2}\sqrt{\mathcal E+\mathcal T}\)。与 \(e_p\) 配对时因其支撑，只需 \(Cp^{(2-\alpha)/2}\sqrt{\mathcal E}\)。再用 BA15 和 Young，BA57 给
\[
 \begin{split}
 \mathcal E\le C\big(&\mathcal T+\beta^{-1}p^2(1+\|H\|^2)
       +(R')^{2-\alpha}\lambda_0^2
       +(p^{-1}+p^2\lambda_0)^2\\
       &\hspace{15mm}+p^{2-\alpha}(p^{-3/2}+p^2\lambda_0)^2\big)
                         \le C p^{-2}.
 \end{split}                                                       \tag{BA58}
\]
特别地 \(\mathcal T=O(\beta^{-5/64})\)，第三项为 \(O(\beta^{-17/320})\)。\(e_p\) 与 \(\bar W-W\) 的配对可用 \(\lambda_0^2+\|e_p\|^2\) 支付。此处正是第二档半径的用途。

每一偏移 \(d\le p^{1/4}\) 上，BA58 给 \(W\) 的该偏移平方至多 \(C p^{-2+15/16}\le C/p\)。再用 BA48 前的 Fourier 截断误差，得到 BA32 及 BA48，后者只需把有限路半径限制为 \(p^{1/4}\)。BA49 的 \(2N+1\) 符合此限。该处 \(X_z u\) 的上端现在多一项 \(C\|z\|_1\|H\|\)，分部后至多 \(C\beta^{-1/2}N^2(1+\beta^{5/16})=o(1)\) 乘力测试的二范数。其余估计无改动。于是 BA50 对这批方向全部成立。此推论控制了可能发散的矩阵在近对角的质量，没有声称总费用有一致常数上端。

## 10　原史反查与仍缺的物理输入

* **紧 \(U(1)\) 与三色 Maxwell。** 在真紧圆群或三份独立积上，\(B_i=0\)，积圆的 Ricci 为零。BA17、19 的非阿贝尔项和 BA33 的颜色强迫都消失。沿单轴给所有正边常速度是有非零单边周期的闭且加权余闭一形式，不能把它计为精确梯度。按 [C36 前的真圆群反查](../physical-cross118/README.md) 和[原磁读数](../../2026-12-14/physical-neutral106/CONTROLS.md)，单色面价系数 \(B_0\log(1/a)\) 且 \(B_0>8\)，先固定物理盒再加细。保留平坦角的普通表有 \(X\to\infty\)，而 \(v_j=\coth(\pi j/32)\) 给 \(K(2)/\sqrt{K(1)K(3)}\) 的上极限至多 \((2\sqrt{v_1v_3}/(v_1+v_3))^{2b_0}<1\)，\(b_0=1,3\)。故普通 S1 已失败。

  对三色自由 Maxwell，取空间 \((x,Y,Z)\)，先在每个固定物理盒加细。第一非零纵波的物理能量 \(E_{\rm ph}=2\pi/x\)，故方盒 \(x=Y\) 给 \(YE_{\rm ph}=2\pi\)，固定 \(Y,Z\) 后拉长 \(x\) 给零。去谐和横向高斯场的配对辅助根为 \(8\sin^2(\pi a/x)\)，乘 \((Y/a)^2\) 后分别趋 \(8\pi^2\) 和零。按 [C36–38](../physical-cross118/README.md) 保留电磁整数通量、固定耦合 \(g>0\) 时，时间 \(j\rho x\) 下每根空间边 \(\ell\) 的因子是 \([\Theta(j\rho g^2\ell^2/(YZ))\Theta(j\rho g^{-2}\ell^2/(YZ))]^3\)，\(\Theta(s)=\sum_n e^{-\pi s n^2}\)。若 \(x=Y\to\infty,\ Z\) 固定，短边给 \((x/(j\rho Z))^3\)，\(X\asymp x^3\)，该因子的三迹比 \(K(1)K(3)/K(2)^2\) 趋 \(64/27\)。固定 \(Y,Z\) 仅拉长 \(x\) 则 \(X\) 有界。若固定时间，两个几何的 \(\log X\) 分别为 \(x^2,x\) 阶。四边同形同放的自由表又与尺度无关。
* **四维共形窗。** 在同放大的固定形状上，若有限极限热迹有真空及正激发，则热秩有界，\(\log K\) 严格凸。这与普通 S1 的有界支相容。含物质的 Banks–Zaks 或热边界超对称模型没有这里的原纯单面密度。即使另有相似的局部响应，BA6 也未将共形极限排除。
* **热临界与三维 Ising。** 若固定物理短边 \(Z_c=1/T_c\)，则 \(Z_c/u_n\to0\)。[C39](../physical-cross118/README.md) 在三维最近邻铁磁 Ising 的 \(2s\times R'\times R'\) 周期盒上给两对径片联合律与边缘积的亲和度 \(\alpha_{R'}\le e^{-c_{\beta,s}^2(R')^2/72}\)，\(K(1)\ge\alpha_{R'}^{-2/3}\)。这里 \(s\ge6\) 固定，任意固定正有限逆温包括临界值，端点条件链有正行列式。该读数本身不能区分热临界，常数也不对 \(s\to\infty\) 一致。

BA28 表明固定路上的领先有序括号可以由局部力**全额支付**。若该剩余量趋零，仍允许全部 BA22 平方同时饱和。若有剩余，BA30 指明其协变差必须趋零。这里没有给这个低频有符号量的更小上端，没有排除饱和，没有控制超慢标量空间本身。上述时间属配置空间，未据此证明普通 S1、单尺度 32、指定相共同正隙或其余物理热表分支。

## 11　离线复算

在本目录执行下列命令，依赖 Python 和 NumPy，固定随机种子为 16520261217。

~~~sh
python3 -I -B check.py
~~~

本次通过 1,431,912 个标量比较，数组按条目计数。

* 在 \(5^4\) 周期格上独立按四段乘积和两条平行搬运路线核对 BA9–14。单边条件 Haar 积分核对带导数系数的 BA23。对随机动量和颜色矩阵核对 BA18–29 的中心相位、转置、色迹和交叉项。
* 由 \(g_4=\int_0^\infty (e^{-2t} I_0(2t))^4dt\) 求积，另用 \(22^4,44^4\) 格直接积分。得到 \(g_4\simeq0.154933390231\)，两种括号下端约 \(6.957868487394,\ 7.957868487394\)，空间下端约 \(6.197335609243\)。星的两项约为 \(a_*=0.071109343,\ b_*=0.073343941\)。
* BA33 用平方距离分组求和，BA49 用球面二、四阶精确节点加对数半径求积。BA51–53 逐个构造四十八维协方差，核对三个读数的条件高斯部分、三乘二矩阵的体积元与平移单调性。BA54–58 用分数核对幂次，另核对两指标带权差分恒等式。脚本也覆盖 §10 的两种伸长、紧圆、共形和 Ising 有限对照。

这些比较复核有限代数与数值常数，未采样研究中的原史。BA35 的原胞压强输入、各弱极限、谱计数和支撑要求均由正文或所引上游证明承担。
