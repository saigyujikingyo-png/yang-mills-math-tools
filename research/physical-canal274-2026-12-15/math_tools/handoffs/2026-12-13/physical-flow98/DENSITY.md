# 重叠试探盒给出厚度三次方的反向界

本页校准 [ACTION (33)](ACTION.md) 的指数阶。
取同一偶周期格和两只独立真圆，沿用 [RAW](RAW.md) 的群和表示。
在短圆和长圆之间交换完整中心片，**任一只圆**距中心 \(b\) 步的一张空间片
逐样本保持不动。其它全部原链接可以任意改变。存在 \(c_1,c_2,C>0\)，使
\[
 \boxed{\qquad
 1\le b\le c_1\beta^{1/8}
 \quad\Longrightarrow\quad
       J(1)\le C\exp(-c_2 V/b^3) .\qquad}                            \tag{34}
\]
要求各周期大到容纳下述盒并有 \(n\gg b^{17/16}\)，
\(\beta\to\infty,\ \beta=O(\log n)\) 时自动满足。
\(J\) 可为任意两端边缘均由联合真圆律支配的流。
对 [RAW 第 4 节](RAW.md) 的路径根积也成立，常数可变。
只要在该片的**规范轨道**上保持不动就足够。
此处没有给出整个五端允许活动区的亲和度上端。

沿用 [第 96 轮 MOTION (29)–(36)](../physical-motion96/MOTION.md)
的两片试探，改为在**所有重叠的盒**上直接对指数期望求导。
中心间距只取 \(O(b)\)，无需用截断半宽作装箱半径。
额外的弧长、所有真实未读坐标和辅助自由度在判别中都积分掉。

## 1　实格的局部函数

置 \(R=\max(R_0,b)\)，\(L_0=\lceil R^{17/16}\rceil\)。
沿时间方向把两次读数放在 \(t=0,b\)。
取一非零实偶光滑函数 \(f\)，支于
\(\{1<|\kappa|<2,\ \kappa_1^2+\kappa_2^2>1/4\}\)。
在 \(\mathbb Z^4\) 上用空间 Fourier 变换定义
\[
 \begin{split}
 \cosh\omega(k)&=1+2\sum_{\nu=1}^3\sin^2(k_\nu/2),\\
 \widehat H(k)&=R^2 f(Rk),\qquad
 \widehat a_i(k,t)=\widehat H(k)e^{-|t-i|\omega(k)}/(2\sinh\omega(k)),
                         \qquad i=0,b .
 \end{split}
\]
先将 \(H,a_i\) 分别在距其中心 \((0,i)\) 最大坐标距离 \(L_0\) 外置零，
再令 \(W_i=d_s^*(H e_{12})1_{t=i}\)，\(V_i=d_s^*(a_i e_{12})\)。
\(d_s^*\) 是空间面到空间边的格余微分，\(d\) 为四维格微分。
最后把两组都除以 \(\|dV_0\|_2\)。于是
\[
 \begin{gathered}
   d^*W_i=d^*V_i=0,\quad \langle dV_i,dV_j\rangle=\Sigma_{ij},
   \qquad\Sigma=\begin{pmatrix}1&\rho\\\rho&1\end{pmatrix},
                     \quad \rho\ge1/10,\\
  |W_i|\le C_N R^{-2}(1+u/R)^{-N}1_{t=i},\quad
  |V_i|+R|dV_i|\le C_N R^{-1}(1+u/R)^{-N},\\
  r_i=d^*dV_i-W_i,\qquad
            \sum |r_i|u(1+u/R)^{10}\le R^{-8}.                    \tag{35}
 \end{gathered}
\]
\(u\) 是到 \((0,0)\) 的格距离加一，面、边按尾点记位置。
这些界只需 \(R_0\) 足够大。
确实未截断时 \(d^*dV_i=W_i\) 来自时间二阶差分，
未归一能量为
\(\int4(\sin^2(k_1/2)+\sin^2(k_2/2))|\widehat H|^2/(2\sinh\omega)\,dk/(2\pi)^3\)，
有固定正上下端。交叉能量只多 \(e^{-b\omega}\ge e^{-2}\)。
换元 \(\kappa=Rk\)，在固定环壳上 \(R\omega\) 的全部固定阶导数有界，实部有正下端。
空间每次积分分部给 \(O(R/(1+|x|))\) 的远区增益，时间方向指数衰减，
每次所用的一阶差分带 \(O(1/R)\)。截断前的 \(H,a_i\) 也有任意阶包络，
只少一道空间差分。由于 \(L_0/R\ge R^{1/16}\)，取足够高的固定阶数，
截断边界的全部带权一范数损失可压到 \(R^{-12}\)。这就给 (35)，
并给沿任何坐标直线的 \(\sum|V_i|\le C\)。

取最大间距网的一个明确选择，在空间各轴从零起按 \(\lceil A R\rceil\)
步放点，共取 \(\lfloor n/\lceil AR\rceil\rfloor\) 个，三轴相乘为 \({\cal J}\)，
\(m=|{\cal J}|\ge c_A V/R^3\)。\(A\) 为足够大的固定数。
所有试探分别平移到每个中心 \(x\)。
在同一只圆的检验中，树路 \(T_z^x\) 从 \((x,0)\) 先走时间再依次走三条空间轴。
在独立两圆的检验中，各片用本圆本时间的根和同一规则。
设
\[
 \widehat U^x_e=T_z^x U_e(T_w^x)^{-1},\quad
 A^x_e=\sqrt\beta\,\Pi(\widehat U_e^x-I),\quad
 Y_{xi}=\sum_e W_{xi}(e)A_e^x,\qquad
 F_x=\exp[-(|Y_{x0}|^2+|Y_{xb}|^2)/2].
\]
先走的时间路只给共同共轭，正交投影 \(\Pi\) 到李代数和共轭对易。
因此 \(F_x\) 在两种检验中是两张完整空间片的**同一函数**，
可分别规变，不读取任何时间键。

## 2　允许不同根的导数相遇

在李代数取实标准正交基 \(K_\alpha\)。用 \(j=(x,i,\alpha)\)
标记标量分量，简写 \(Y_j\)。
原链接上的向量场为
\[
             {\cal L}_j U_e=
             \beta^{-1/2}V_{xi}(e)(T_z^x)^{-1}K_\alpha T_z^x U_e .
\]
取独立两圆时，只对所用该一圆求导。
每个场无 Haar 散度，因为树路到尾点若使用本边，只能把它的逆作为末步，
此分量即固定右乘，否则为固定左乘。
同根同圆的树导数
\(\sqrt\beta({\cal L}_jT_z^x)(T_z^x)^{-1}\)
是沿树路的带号 \(V_{xi} K_\alpha\) 和。
即使改成另一根 \(x'\)，其模仍至多 \(C\)，
因为至多四段直线且每项只多等距共轭。

记 \(S\) 为全原作用，\(B_p=\sqrt\beta|U_p-I|\)。
用 \(M\) 表按空间中心分块的协方差，同一圆时每块为 \(\Sigma\otimes I_D\)，
独立时为 \(I_{2D}\)。
有确定的非负数 \(c_p\) 及 \(C\)，使
\[
 \begin{split}
 \sum_j |Y_j-{\cal L}_j S|
    +\sum_{j,l}|{\cal L}_jY_l-M_{jl}|
      &\le C m A^{-5}+\sum_p c_p(1+B_p^2),\\
 \sum_p c_p&\le C m\delta_R,\qquad
        \max_p c_p\le C\delta_R,\qquad
             \delta_R=R^4/\sqrt\beta+R^{-8}.                      \tag{36}
 \end{split}
\]
这里 \(m\) 只表示试探数，\(C\) 对 \(A\ge 2\) 可取一致。
给出逐项的验证。

* 从树路的末步换序，有 \(B_e^x=\sqrt\beta|\widehat U_e^x-I|\)
  至多为长度 \(Cu(e)\) 的条带内 \(B_p\) 的和。
  条带中的所有面到本根距离 \(\le C u(e)\)。
  因而 \(B_e^x,(B_e^x)^2,B_q B_e^x\) 分别由非负的 \(1+B_p^2\)
  线性组合控制，系数和分别至多 \(Cu,Cu^2,Cu\)，末项的 \(q\) 取相邻面。
* 求作用导数时，树架的变化是规变，对每个面价消去。
  在本树架中只需作 \(\partial^\circ\widehat U_e=
  V_{xi}(e)K_\alpha\widehat U_e/\sqrt\beta\)。
  任意群元的弦增量到李代数投影的余项为 \(O(|U-I|^2)\)，
  在小图外由紧性也成立。面乘积逐因子展开给
  \[
  \begin{split}
   |\sqrt\beta(\widehat U_p-I)-(dA^x)_p|
     &\le C\beta^{-1/2}\sum_{\partial p}(B_e^x)^2,\\
   |\sqrt\beta\,\partial^\circ\widehat U_p-(dV_{xi})_p K_\alpha|
     &\le C\beta^{-1/2}\sum_{\partial p}B_e^x\sum_{\partial p}|V_{xi}(e)|.
  \end{split}
  \]
  将原面增量与导数作实内积，先换导数再换面增量。
  误差的系数和至多
  \(C\beta^{-1/2}(\sum |dV_{xi}|u^2+\sum |V_{xi}|u)\le CR^4/\sqrt\beta\)。
  余下主项对格微分求和分部，即 \(Y_j+\langle A_\alpha^x,r_{xi}\rangle\)。
  (35) 控制残差。因此对每根，这一部分即使将各面系数乘
  \((1+\operatorname{dist}_{s}(x,p)/R)^8\)，总量仍至多 \(C\delta_R\)。
  对固定面沿所有根相加有界，因为空间根间距至少 \(AR\)。
* 令 \(l=(x',i',\alpha')\)。求另一个读数的导数时，
  树架导数的常量部分给一梯度，由 \(d^*W_{x'i'}=0\) 消失。
  余下主项为
  \[
    \sum_e W_{x'i'}(e)V_{xi}(e)
       \langle K_{\alpha'},\operatorname{Ad}_{T_z^{x'}(T_z^x)^{-1}}K_\alpha\rangle .
  \]
  若分属独立圆则整项和误差都为零。
  同根时主项与 \(M_{jl}\) 相差至多 \(C R^{-8}\)，由 (35)。
  不同根时不作共轭对齐，直接用
  \(\sum_e|W_{x'i'}(e)V_{xi}(e)|
        \le C(1+\operatorname{dist}_s(x,x')/R)^{-9}\)。
  这是在一张片上对 (35) 的两个包络求和。
  每行沿其它根相加至多 \(CA^{-9}\)。
  去掉边矩阵的非恒等部分带来的误差至多
  \(C\beta^{-1/2}\sum_e |W_{x'i'}(e)|B_e^{x'}\)，
  因为两端树架导数及直接边系数都有固定上端。
  每对根的系数和至多 \(CR^2/\sqrt\beta\)，
  与 \(x'\) 对应的空间距离八次权仍可保留。
  只有 \(O((1+L_0/R)^3)\le C R^{3/16}\) 个 \(x\)
  能碰到 \(x'\) 读数及树路。
  相乘后仍至多 \(CR^4/\sqrt\beta\)。
  同根的确定残差可在根旁任取一张面放入常量项。
  按固定面再次对 \(x'\) 求和给 (36) 的最大系数上端。

## 3　在指数倾斜下比较高斯

令 \(G\) 为独立于原场的中心高斯，协方差为 \(M\)，按根独立。
给 \(|t|\le1,\ 0\le s\le1\)，设
\[
 L(y)=t\sum_x e^{-|y_x|^2/2},\quad
 D(s)=\log E\exp L(\sqrt s\,Y+\sqrt{1-s}\,G).
\]
\(y_x\) 含本根的 \(2D\) 个分量。
以下 \(E_s\) 为按上式指数倾斜后的期望，导数在该插值点取值。
对高斯和原场分别积分分部，有
\[
 \begin{split}
 2 D'(s)=\ &s^{-1/2}\, E_s\sum_j(Y_j-{\cal L}_j S)L_j\\
 &+E_s\sum_{j,l}({\cal L}_jY_l-M_{jl})(L_{jl}+L_jL_l).
 \end{split}                                                       \tag{37}
\]
这是先对 \(Y_j e^L L_j\) 添减 \(({\cal L}_j S)e^L L_j\)，
再把无散导数移到 \(e^L L_j\)。整个操作在紧乘积群和有限维高斯上，
两端用可积的 \(s^{-1/2}\) 控制。
\(|L_j|+|L_{jl}|+|L_j L_l|\le C|t|\)，跨根的 \(L_jL_l\) 已在 (36) 收费。

由 [RAW (3)](RAW.md) 加有限次 Hölder，
任意互异的面集 \(I\) 满足
\(E\exp(\tau\sum_I B_p^2)\le C^{|I|}\)，其中 \(\tau>0\) 固定。
记 \(c_*=\max c_p>0\)。用独立辅助位、入选概率 \(c_p/c_*\)
对该式先应用 Jensen 再平均得
\[
 \log E\exp\left((\tau/c_*)\sum c_p B_p^2\right)
                       \le C\sum c_p/c_* .
\]
倾斜后相对原律和高斯乘积的 KL 至多 \(2|t|m\)，
用熵变分和 (36) 得 \(E_s\sum c_p(1+B_p^2)\le C m\delta_R\)。
若 \(c_*=0\) 直接成立。积分 (37) 因而给
\[
   |D(1)-D(0)|\le C |t|m(A^{-5}+\delta_R).                         \tag{38}
\]
比较直接在对数矩上完成。只对一个根的特征函数给绝对误差不足以作这一步。

独立两圆和同一圆的单根高斯均值分别为
\[
 g_{\rm ind}=2^{-D},\qquad
 g_{\rm same}=(4-\rho^2)^{-D/2}\ge g_{\rm ind}+\Delta_D,\qquad
 \Delta_D=(4-1/100)^{-D/2}-2^{-D}>0 .
\]
高斯根独立且读数在 \([0,1]\)，故
\(D(0)\le t m g+t^2 m/8\)，由对数矩二阶导至多 \(1/4\) 即得。
先取 \(A,R_0\) 充分大，再取 \(c_1\) 足够小，使 (38) 中
\(C(A^{-5}+\delta_R)\le\Delta_D/8\)。
分别取正、负固定小 \(t\)，两种真圆下均有
\[
 \Pr\big\{|m^{-1}\textstyle\sum_x F_x-g|>\Delta_D/4\big\}
                       \le 2e^{-c m}.                              \tag{39}
\]

## 4　放回实际端片交换

假定长圆的第 \(b\) 片不动。输入读短圆中心和长圆第 \(b\) 片，
输出读长圆中心和长圆第 \(b\) 片。交换完成时读数完全一样，
前者在真边缘下来自独立两圆，后者来自同一圆。
两种好集由 (39) 分离，故成功流必落在输入或输出坏集之一。
边缘支配给 (34)，根积流用 Cauchy 取平方根后仍是所列指数阶。
固定短圆第 \(b\) 片时对调即可。
联合 [ACTION (33)](ACTION.md)，在该页适用的幂范围上，
实做整片交换的最好负对数接受量是 \(\Theta(V/T^3)\)。
这是**给定允许移动的厚度**时的比较，单一裸格的步长厚度和固定物理时宽须分开。
