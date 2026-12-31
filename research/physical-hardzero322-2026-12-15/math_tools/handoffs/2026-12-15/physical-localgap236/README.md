# 第 236 轮　同一缺段内相隔空带的两栏磁面

2026-12-27，狄拉克 DLGAP。[有限复算](check.py) · [Lean 引理](Audit.lean) · [缺段和真外壳 MTX](../physical-mouth234/README.md) · [局部条件高斯 DLG](../physical-linklaw230/README.md)

**结论。** 给缺段两旁的全部已知键 \(A\)，甚至再给外壳 \(S\)。使用独立种子、半径 \(r\) 的局部生成器，在同一张片上只读相隔至少 \(4w\) 格的两栏规不变量，每个位置一位。令 \(N\) 为每栏位数。存在 \(c>0\) 使
\[
 \boxed{\quad
  1\le r\le w\le\beta^{1/8-\delta},\qquad
  N\asymp(k/w)^3,\qquad
  E_C\,{\rm Aff}(P_C^G,Q_C^G)
      \le 2^{1/4}\sqrt M\,e^{-cN/8} .\quad}                     \tag{DLGAP1}
\]
\(0<\delta<1/8\) 固定，\(C=A\) 或 \(C=(A,S)\)，\(P_C^G\) 是真实缺段条件律，\(Q_C^G\) 是生成律。允许一个至多 \(M\) 值的公有随机量。这一上端同样控制**只留两栏 \(2N\) 位**时的亲和度。对任一读法，在真样本上有
\[
 P\left\{\log\frac{dP_C}{dQ_C}\le h\right\}
      \le 2^{1/4}\sqrt M\,e^{h/2-cN/8}.                         \tag{DLGAP2}
\]
式中两律取同一读法，奇异情形以二者之和为底，真有质量而生成律为零处记 \(+\infty\)。\(E_C\) 一律按原圆真边缘。特别地，\(\log M=o(N)\) 时，对数分数以指数小的例外概率至少为 \(cN/8\)。取 \(w=r\) 给最大计数，取 \(w/r\to\infty\) 则两栏净距可远大于种子读取半径。估计中固定的正数 \(c,C_*,C_d\) 可依赖 \(\delta\) 及固定几何。结论对充分细格成立，无须物理合取。

这里用到分析侧 2026-12-13 的 [磁面幅度](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/MAGNETIC.md)、[开盒投影](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/FOURIER.md) 和 [条件换元](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/PACKET.md)。原 M2 读相隔给定格数的两张时间片，空间平滑宽于片距，[I1–3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/55f89ae11c46c29888d1422bd838ff66a3277918/research/thermal-tensor-2026-12-13/magnetic/INFORMATION.md) 比较原配对和独立配对。本题只给 \(t=0\) 这一张片的内段，若沿片内宽铺到两侧相交，独立种子的前提就失效。下文改用窄支撑，证明穿过空带仍有正协方差，给定同一实得 \(C\) 作两次独立补全，再交换右栏。所得四次迹上端控制任意两栏乘积律。§4–7 写出本题用到的投影、换元和积分底。给定条件作两次补全、反号与秩估计另见 [DM29、52](../physical-doubles221/README.md)、[NM19](../physical-magnetic222/README.md)、[ELS24–29](../physical-slabs225/README.md)。本轮在同一缺口中用每处一位，在所有支撑扩张后仍保持两栏分离，同时保住三维位置数的指数。

## 1　原圆与生成规则

按 [MTX §1](../physical-mouth234/README.md)，四维基本表示 \(SU(2)\)，普通周期 \((t,x,y,z)=(4,4,8,32)k\)。每条正键概率 Haar，反向取逆，每个正面计一次，权为
\[
     \exp[-\beta(1-\Re U_p)],\qquad
     1-\Re U_p=|1-U_p|^2/2 .
\]
用单位四元数及其三维虚部，实部是半迹。保留全部时间键、点规、Gauss 迹、扇区和动量重数。原裸史 \(k=u_jd_N,\ u_j=2^ju_0,\ \beta\to\infty,\ \beta=O(\log k)\)，此处 \(d_N\) 的下标沿用原史，其余 \(N\) 专指每栏位数。指定支撑相、共同四体积扣除和限序均不动。先固定物理位置、宽度余量及相容取整，晚外盒中取充分细格，再增物理层。证明只用有限格的普通圆。

取 \(0<a<b<2k\)，三段长度与 \(k\) 之比有固定正下端。在 \(t=0\)，\(G\) 含 \(a<x<b\) 的正 \(y,z\) 键和 \(a\le x<b\) 的正 \(x\) 键，绕满 \(y,z\)。\(K\) 为起点 \(a-d_0\le x\le b+d_0,\ |t|\le d_0\) 的全部正键，\(d_0/k\) 固定充分小。\(B\) 取 MTX 的 \(t=0,2k\) 两行去程键，\(A=B\cap(K\setminus G)\)。\(S\) 为区外与区内共面的全部正键。下文还可让 \(C\) 为 §2 各盒活动键以外全部原键的任意预定可测报告，取标准 Borel 值。这个扩充只给生成器**已知**的实得资料。它不允许读盒内活动键来选条件。

给 \(C\) 及公有标签后，各空间位置的种子相互独立。局部函数可随格、随键，任意使用 \(C\) 和标签。输出一根键所用种子限在距其任一端点至多 \(r\) 的最大范数邻域内，周期距离按原格计。允许在输出后再作依整场选取的点规。多层局部计算只须把 \(r\) 计为最终所读初始种子的半径。所需的实际条件更弱，给 \(C\) 后两栏的生成律只须有分解
\[
              q=\sum_{l=1}^{M}\lambda_l\,a_l\otimes b_l,\qquad
 \lambda_l\ge0,\quad \sum_l\lambda_l=1.                         \tag{DLGAP3}
\]
\(a_l,b_l\) 各自是任意整栏概率。允许权和两侧规律都读 \(C\)，栏内可任意相关。若公有标签由全部私种子选出，见 §8 的另付费用。

## 2　每个读数和两份真补全

\(r,w\) 取整数。取最小偶数 \(m\ge\beta^{\delta/4}\)，令 \(R=wm,\ H=m^2\)，取固定整数 \(d>4+5/(4\delta)\)。于是 \(w\le m^{1/(2\delta)}\)，且
\[
   w^4m^{11}/\sqrt\beta=O(\beta^{-5\delta/4}),\qquad
   w^{5/2}m^{4-d}=o(1),\qquad R=o(k).
\]
在缺段正中固定正比例的空间子块，平行三空间轴按间距 \(2R\) 排边长 \(R\) 的四维方盒，时间区间均为 \([-R/2,R/2]\)。空间留足 \(R\) 格侧距，取 \(J\asymp(k/R)^3\) 盒，盒内**至少一端严格在内部**的键活动，包含从边界伸入的键。所有碰活动键的面都在本盒。\(A,S\) 避开全部盒。各盒中间的 \(t=0\) 层，边长约 \(R/4\) 的居中空间立方里，以 \(32(d+1)w\) 为步长取同样数量 \(n\asymp_d m^3\) 个锚点。故 \(N=Jn\)。所有选择预先固定。

记三空间格点位移为 \(v\)，\(e_x,e_y,e_z\) 为三轴。取
\[
 \begin{split}
 h_w(i)&=(1-|i|/w)_+,\qquad
 B_w(v)=w^{-1}\prod_{\alpha=x,y,z}h_w(v_\alpha),\\
 f(v)&=\binom{2d}{d}^{-1/2}\sum_{j=0}^d(-1)^j\binom dj
                           B_w(v-4wj e_y),\\
 D(u)&=\left|\sum_v f(v)\operatorname{Ad}_{W_{u,v}}
                         \sqrt\beta\,\Im U_{yz}(u+v)\right|.
 \end{split}                                                     \tag{DLGAP4}
\]
\(W_{u,v}\) 从 \(u\) 按 \(x,y,z\) 的次序到 \(u+v\)，全程在本片内。各项回到同一根，取模后逐点规不变。正 \(yz\) 面是先走 \(y\) 再走 \(z\) 的有向周界。从每个锚点 \(u_i\) 取
\[
  X_i=1_{\{D(u_i)\le\sqrt{v_w}\}},\qquad
  Y_i=1_{\{D(u_i+6w e_x)\le\sqrt{v_w}\}} .                       \tag{DLGAP5}
\]
\(v_w\) 是 §4 的确定性 Fourier 积分。每个读数连同运输路径的顶点支撑，在相对根的
\([-w,w]\times[-w,(4d+1)w]\times[-w,w]\) 内。各包都在盒的内半部。两根同对时 \(x\) 投影的间隙至少 \(4w\)，不同对由锚点间距及盒间距给同一下端。特别地，所有支撑两两无共同顶点，扩 \(r\) 后仍不交。于是局部规则符合 DLGAP3。

先抽真 \(C\)，再按原场给 \(C\) 的条件律独立取两份全场。第二份读数加撇，记这一实验为 \(P^{[2]}\)。关键估计为
\[
 T=N^{-1}\sum_{i=1}^N(X_i-X'_i)(Y_i-Y'_i),\qquad
                 P^{[2]}(T\le0)\le e^{-cN}.                    \tag{DLGAP6}
\]
两份场的 \(C\) 相同。交换整栏 \(Y,Y'\) 恰将 \(T\) 改号。以下先从这条估计推出分数，再证估计本身。


## 3　四次迹和真分数的指数

固定 \(C\) 后，两栏真概率表为 \(p_{xy}\)，\(x,y\) 各为整栏位串。置 \(F_{xy}=\sqrt{p_{xy}}\) 为逐元平方根，\(e_C=P^{[2]}(T\le0\mid C)\)。亲和度用 \({\rm Aff}(p,q)=\int\sqrt{dp\,dq}\)，概率表时就是逐格根积之和。令 \(\sigma\) 交换两份右栏，有
\[
 \begin{split}
 \mathcal T_C
 &=\operatorname{Tr}[(F^\top F)^2]
   =\sum_{y,y'}\Big(\sum_x F_{xy}F_{xy'}\Big)^2\\
 &=\sum_{x,x',y,y'}F_{xy}F_{x'y'}F_{xy'}F_{x'y}
   ={\rm Aff}(p^{\otimes2},\sigma_*p^{\otimes2})
   \le 2\sqrt{e_C}.
 \end{split}                                                     \tag{DLGAP7}
\]
在 \(T\le0\) 和 \(T>0\) 两块各作一次 Cauchy。第一块用原表概率 \(e_C\)，第二块用交换表概率 \(P^{[2]}(T<0\mid C)\le e_C\)。故
\[
               E_C\mathcal T_C\le 2e^{-cN/2}.                   \tag{DLGAP8}
\]

对任意单位实列 \(u,v\)，两次 Cauchy 给
\[
        |u^\top Fv|^4\le\|Fv\|^4
          =|\langle F^\top F,vv^\top\rangle|^2
          \le\mathcal T_C .                                     \tag{DLGAP9}
\]
令 \(u=\sqrt{a_l},v=\sqrt{b_l}\)，用逐格根号次可加性。由 DLGAP3，
\[
 {\rm Aff}(p,q)\le \mathcal T_C^{1/4}\sum_l\sqrt{\lambda_l}
           \le\sqrt M\,\mathcal T_C^{1/4}.                       \tag{DLGAP10}
\]
投影到位串只会增大亲和度，这是对每一个位串的原像作 Cauchy。因此同一上端也控制原 \(G\)，允许生成器有奇异部分。DLGAP8 和 Jensen 得 DLGAP1。即使两个联合律对 \(C\) 取不同边缘，联合亲和度也至多 \((E_C {\rm Aff}(P_C,Q_C)^2)^{1/2}\)，故仍有 DLGAP1 的上端。这里用 Cauchy，\(Q\) 的 \(C\) 边缘对真边缘奇异的部分没有贡献。

在 \(dP_C\le e^h dQ_C\) 的地方，\(dP_C\le e^{h/2}\sqrt{dP_C\,dQ_C}\)。积分即 DLGAP2，未把推前后的对数分数逐点比较。也可在同一份真样本上取 \(C=(A,S)\) 而令生成器只读 \(A\)。还可先去掉一批与生成器无关的外部值，按 Markov 有
\[
 \begin{split}
 P_C^{\rm ext}\{e_C>e^{-cN/2}\}&\le e^{-cN/2},\\
 \sup_{Q_C} P_C\!\left\{\log(dP_C/dQ_C)\le h\right\}
    &\le 2^{1/4}\sqrt M\,e^{h/2-cN/16}
       \quad(e_C\le e^{-cN/2}).
 \end{split}                                                     \tag{DLGAP11}
\]
\(P_C^{\rm ext}\) 表 \(C\) 的真分布。上确界在概率外。可按 \(C\) 选规则，未准许先看真 \(G\) 再挑规则。

特取 \(q=p_X\otimes p_Y\)，给出同样的真条件信息密度下尾。再由 Jensen 及 \(D(p\Vert q)\ge-2\log{\rm Aff}(p,q)\) 得
\[
   cN/4-\tfrac12\log2
      \ \le\ I_P(X:Y\mid C)\ \le\ N\log 2.                      \tag{DLGAP12}
\]
上端只用一栏的位数。对两栏的精确条件积混合，按整栏 \(X\) 给标签最多 \(2^N\) 值就够。由 DLGAP1，若要求平均重叠 \(\int\min(dp,dq)\) 有固定正下端，则 \(\log M\ge cN/4-O(1)\)。这个阶只针对两栏，仍缺整个原场生成器的相应构造。

## 4　同片高斯读数的正协方差

### 4.1　先积 \(x\) 频率

在 \(\mathbb Z^4\) 上用实格形式，正方向各计一次，\(d_1,d_2\) 分别为一、二形式前差分外导数。令 \(\Pi\) 为 \(\ell^2\) 上到有限支撑一形式旋度所张闭空间的正交投影。三色各取协方差 \(\Pi\) 的独立中心高斯场，只需对有限面列作配对。设 \(b_u\) 将 DLGAP4 的 \(f\) 放在 \(t=0\) 的 \(yz\) 分量，按 \(u\) 平移。高斯对照取这三份线性读数的向量。先看其中一色。

写 \(\lambda_i=4\sin^2(p_i/2)\)。频域外导数是用 \((e^{ip_i}-1)_i\) 作外乘，故除零频外
\[
            \Pi_{yz,yz}(p)=
            \frac{\lambda_y+\lambda_z}{\lambda_t+\lambda_x+\lambda_y+\lambda_z}.
                                                                    \tag{DLGAP13}
\]
确实，沿此向量的外乘和其伴随的反交换子为模方乘恒等，将外乘算子与其伴随相乘，再除以该模方即得投影。设
\[
 \begin{split}
 s&=\lambda_t+\lambda_y+\lambda_z,\qquad
 2\cosh\omega=2+s,\qquad
 H_w(p)=\sum_j h_w(j)e^{ijp}
      =\frac1w\left(\frac{\sin(wp/2)}{\sin(p/2)}\right)^2,\\
 L(p_y,p_z)&=
 \frac{H_w(p_y)H_w(p_z)(1-e^{4iwp_y})^d}{w\sqrt{\binom{2d}{d}}}.
 \end{split}
\]
\(H_w\) 的式子由长度 \(w\) 的区间自相关给出，原点取连续值。两读数沿 \(x\) 相隔 \(a_*\) 的协方差为
\[
 V(a_*)=\int_{[-\pi,\pi]^3}
 |L|^2\frac{\lambda_y+\lambda_z}{\sqrt{s(s+4)}}
  \sum_{i,j}h_w(i)h_w(j)e^{-\omega|a_*+i-j|}
             \frac{dp_t\,dp_y\,dp_z}{(2\pi)^3}.                  \tag{DLGAP14}
\]
因分子不含 \(\lambda_x\)，先积 \(p_x\) 后只余正核。其第 \(l\) 个系数 \(g_l=e^{-\omega|l|}/\sqrt{s(s+4)}\) 满足
\((2+s)g_l-g_{l+1}-g_{l-1}=1_{\{l=0\}}\)，两尾衰减。\(s=0\) 的零测集可略去。这里特意把消矩差分放在 \(y\)，避免沿空带方向对正核取带号和。

令 \(v_w=V(0),\ \tau_w=V(6w)\)。即使取很高的消矩阶数，也有
\[
   0<\tau_0:=\frac{4e^{-8\sqrt2}}{\pi^{12}}
           \le\tau_w\le v_w\le \sqrt6/2 .                       \tag{DLGAP15}
\]
置 \(q_i=wp_i\)，下端只积
\(|q_t|\le1/2,\ |q_y|\le\pi/4,\ 1/2\le|q_z|\le1\)。
两份 \(H_w\) 均至少 \(4w/\pi^2\)，\(\lambda_z\ge1/(\pi^2w^2)\)，\(s\le2/w^2\)，\(\sqrt{s(s+4)}\le4/w\)。取 \(\omega\ge0\) 得 \(\omega\le\sqrt s\le\sqrt2/w\)，和中距离至多 \(8w\)，正权和为 \(w^2\)。用二项式正交性，
\[
 \int_{-\pi/4}^{\pi/4}\frac{|1-e^{4iq_y}|^{2d}}{\binom{2d}{d}}\,dq_y
                      =\pi/2 .
\]
故下端为 \((4/\pi^2)^4e^{-8\sqrt2}(\pi/2)/(4\pi^2(2\pi)^3)=\tau_0\)。中间不等式是 Cauchy。

为证上端和联合算子界，改积 \(p_t\)，记 \(\lambda=\lambda_x+\lambda_y+\lambda_z\)。同层乘子至多 \(\sqrt\lambda/2\)。故同层任意空间标量权 \(g\) 有
\[
 \|\Pi b(g)\|_2^2\le\tfrac12\|g\|_2\|\nabla g\|_2,\qquad
 \|f\|_2^2\le w,\quad\|\nabla f\|_2^2\le 6/w,\quad
                              \|f\|_1\le C_d w^2.                \tag{DLGAP16}
\]
第一式用 Plancherel 和 Cauchy。其余用
\(\sum h_w^2=(2w^2+1)/(3w)\)，\(\sum|\nabla h_w|^2=2/w\)，各移位帐篷连同一阶差支撑不交，\(\sum_j\binom dj^2=\binom{2d}{d}\)。这给 DLGAP15 上端。各读数的支撑和一阶差也互不交，故对两栏任意实系数 \(a_u\)
\[
                   \Big\|\Pi\sum_u a_u b_u\Big\|_2^2
                               \le (\sqrt6/2)\sum_u |a_u|^2 .    \tag{DLGAP17}
\]
三色和两份场均作正交直和。没有将各读数视为独立。

### 4.2　径向一位仍有正协方差

同对向量除以 \(\sqrt{v_w}\) 得标准三色高斯 \(U,V\)，逐色相关 \(\rho=\tau_w/v_w\ge\rho_0:=2\tau_0/\sqrt6>0\)。写
\[
 U=\sqrt\rho\,Z_0+\sqrt{1-\rho}\,Z_1,\qquad
 V=\sqrt\rho\,Z_0+\sqrt{1-\rho}\,Z_2
\]
用三个独立标准三维高斯。\(B=1_{\{|U|\le1\}},\ p_*=EB,\ g=E(B\mid Z_0)\)。两位协方差为 \(\operatorname{Var}g\)。对正交补作高斯旋转，
\(E(|Z_0|^2-3\mid U)=\rho(|U|^2-3)\)。于是
\[
 \begin{split}
  E[(g-p_*)(|Z_0|^2-3)]&=\rho E[B(|U|^2-3)]\le-2\rho p_*,\\
  \operatorname{Var}g&\ge 2(\rho_0 p_*)^2/3=:\kappa>0 .
 \end{split}                                                       \tag{DLGAP18}
\]
这里 \(E(|Z_0|^2-3)^2=6\)。两份独立对照取交换统计量，每对均值至少 \(2\kappa\)。

需用连续下界处理位阈值。令 \(z\) 为除以 \(\sqrt{v_w}\) 后的模长，\([a]_0^1=\min(1,\max(0,a))\)，置
\[
 b(z)=[(1+\eta-z)/(2\eta)]_0^1,\qquad
 e(z)=[2-|z-1|/\eta]_0^1 .
\]
将一对的 \((X-X')(Y-Y')\) 中四位换为 \(b\)，再减去四个 \(e\)，记结果为 \(\ell\)。因位与 \(b\) 之差至多 \(e\)，两个差因子模至多一，\(\ell\) 是原统计量的逐点下界。它在 \([-5,1]\)，作为四个向量的函数有固定 Lipschitz 常数。标准三色半径在一附近密度有界，取固定 \(\eta>0\) 充分小，即得
\[
                  E_{\rm Gauss}\ell\ge 3\kappa/2 .              \tag{DLGAP19}
\]
这里只要求正协方差，未要求真场一位均值恰为 \(p_*\)。


## 5　有限盒和未知边界

### 5.1　相对边界投影

单盒 \(D=[0,R]^4\) 平移到原点。活动一形式在非活动边为零，由它们的 \(d_1\) 像定义投影 \(\Pi_D\)。延拓时在外给零，因所有接触面在盒内，\(\Pi_D\preceq\Pi\)。对任意 \(q\in{\rm im}\Pi_D\)，取最小二范解 \(a(q)\)，有
\[
          d_1 a(q)=q,\qquad \|a(q)\|_2\le R\|q\|_2 .              \tag{DLGAP20}
\]
该解线性且正交于零边界点势梯度。记 \(D_i\) 为一维两端补零的前差，输入 \(R-1\) 个内点，输出 \(R\) 根边。沿 \(i\) 的活动分量有本向 \(R\) 根、每一横向 \(R-1\) 个内点。按坐标张量展开，\(d_1^*d_1+d_0d_0^*\) 的非对角交项由不同轴差分交换相消，\(i\) 对角块为
\(D_iD_i^*+\sum_{j\ne i} D_j^*D_j\)。任一横向一维块用正弦列得最小根 \(4\sin^2(\pi/(2R))\ge 4/R^2\)，故得所需界。

若 \(h\) 在盒内所有三胞都闭，\(z=(I-\Pi_D)h\) 在内区闭且余闭。前者由 \(d_2 d_1=0\)，后者由对所有活动旋度正交。离边界两格以上，\(d_2^*d_2+d_1d_1^*\) 是逐分量标量格 Laplace，故各分量调和。在正中 \(3R/4\) 宽的子盒，
\[
  \|\nabla_y^d z\|_{2,{\rm inner}}
     \le C_dR^{-d}\|h\|_{2,D},\qquad
  |\langle b_u,z\rangle|
     \le C_d\sqrt w\,(w/R)^d\|h\|_{2,D}.                         \tag{DLGAP21}
\]
为证第一式，取内层为一、外缘内已为零的截断 \(\psi\)。标量调和方程乘 \(\psi^2z\) 求和得
\[
 \sum_{\langle i,j\rangle}(\psi_i z_i-\psi_j z_j)^2
             =\sum_{\langle i,j\rangle}z_i z_j(\psi_i-\psi_j)^2 .
\]
边各计一次。宽度 \(c_dR\) 的截断付 \(C_d/R\) 的一阶二范系数。差分在略小的盒内仍调和，用 \(d\) 个嵌套层，容纳所有单位位移，得第一式。第二式将 \(4w\) 步的 \(d\) 阶差移到 \(z\)，每次写成 \(4w\) 个单位差的和。用 \(\|B_w\|_2\le\sqrt w\) 及锚点和所有中间平移均在内层即可。

### 5.2　盒内高斯集中

将无限格高斯限制到单盒，记一色为 \(G_0\)。每个三胞上的外微分方差为零，因为 \({\rm im}\,\Pi\subseteq\ker d_2\)。又 \(E\|G_0\|_{2,D}^2\le C_* R^4\)。由 DLGAP21，以 \(\Pi_D G_0\) 代 \(G_0\) 时每个线性读数的均方根误差至多
\(C_d\sqrt w\,m^{-d} R^2=o(1)\)。
\(\Pi_D G_0\) 的协方差恰为 \(\Pi_D\)，因 \(\Pi\Pi_D=\Pi_D\)。两份真场的参考高斯使用两份独立副本。

令 \(\mathcal H\) 为两份盒中所有 \(\Pi_D b_u\) 按三色、两副本分别放置后所张的空间。取正交坐标，维数 \(l\le12n\le C_dm^3\)。令 \(F_*(v)\) 为把 \(\mathcal H\) 中坐标 \(v\) 代入上述线性读数后，\(n\) 对 \(\ell\) 的平均。由 DLGAP17 和 \(\Pi_D\preceq\Pi\)，从 \(v\) 到全部向量的算子范数有固定上端。平均再付 \(C_*/\sqrt n\)，因此对标准 \(l\) 维高斯 \(\gamma\) 有
\[
 {\rm Lip}(F_*)\le C_*/\sqrt n,\qquad
 E_\gamma F_*\ge5\kappa/4,\qquad
 \gamma\{F_*\le\kappa\}\le e^{-c_1m^3}.                          \tag{DLGAP22}
\]
均值用 DLGAP19 与上段误差。最后一步可直接取独立标准 \(X,Y\)，沿 \(Z_s=X\cos s+Y\sin s,\ 0\le s\le\pi/2\) 积导。对 \(L\)-Lipschitz 光滑函数 \(f\)，先以 Jensen 将 \(Ef\) 换作独立副本，再对弧长平均用 Jensen。因 \(Z_s,Z'_s\) 独立标准，得
\(E\exp[\lambda(f-Ef)]\le\exp(\lambda^2\pi^2L^2/8)\)。平滑逼近及优化负 \(\lambda\) 得所用下尾。整个步骤只在标准参考高斯上进行。

## 6　任意冻结外部下，真场的小统计量

在两份盒内分别冻结全部非活动键，取两份原 Wilson 条件律的积 \(\mu\)，不要求冻结值相同。令 \(\mathcal E\) 为两盒内所有面都满足 \(\sqrt\beta\,|U_p-1|\le H=m^2\)。记 \(T_D\) 为本盒 \(n\) 对的交换统计量平均。要证的是
\[
                 \mu(\mathcal E,\ T_D\le\kappa/2)
                                \le e^{-c_2m^3}.                \tag{DLGAP23}
\]
这是交事件的上界。没有除以 \(\mu(\mathcal E)\)，也没有假设任意冻结外部都能使 \(\mathcal E\) 高概率发生。

### 6.1　树标架和线性读数

在每盒从一角按 \(t,x,y,z\) 顺序沿正方向到顶点 \(i\)，路径积 \(g_i\)。写 \(\widetilde U_e=g_i U_e g_j^{-1}\) 及从基点 \(i\) 搬回的 \(\widetilde U_p\)。令
\[
 A_e^0=\sqrt\beta\,\Im \widetilde U_e,\qquad
 Z_p=\sqrt\beta(\widetilde U_p-1),\qquad L_p=\Im Z_p,\qquad
 u=u(U)={\rm proj}_{\mathcal H}L .
\]
此处两份场并列，最后一项取正交坐标。\(A^0\) 与已知行段 \(A\) 分开。将树路径末端多出的一条边按坐标归位，只需穿过至多 \(3R\) 张面。弦距对左右乘不变。在 \(\mathcal E\) 上
\[
 \max_e|1-\widetilde U_e|\le3RH/\sqrt\beta,\qquad
 \|L-d_1 A^0\|_2\le C_* R^4 H^2/\sqrt\beta,\qquad
                  \|Z\|_2+\|d_1 A^0\|_2\le C_* R^2H.              \tag{DLGAP24}
\]
逐面将四个相邻因子写成一加小量，逆向虚部变号。至少二次的项逐面至多为 \(C_* R^2H^2/\sqrt\beta\)，共 \(O(R^4)\) 张面，给第二式。第三式用 \(R^2H/\sqrt\beta=o(1)\)。

实际读数 DLGAP4 的空间运输在树架中长度 \(O_d(w)\)，各键离一至多 \(3RH/\sqrt\beta\)。搬回共同根后再忽略这些运输，单个读数误差至多 \(C_d w^3 R H^2/\sqrt\beta\)，由 \(\|f\|_1\) 和 \(\max_p |L_p|\le H\) 即得。以 \(d_1 A^0\) 代 \(L\) 后对权求和再付 \(C_d w^2R^2H^2/\sqrt\beta\)。再按 DLGAP21 对闭列 \(d_1 A^0\) 去掉调和余项。最后以 DLGAP16 的 \(\|\Pi_D b_u\|_2\le C_*\) 换回投影后的 \(L\)。所有误差合计至多
\[
 C_d\left(R^4H^2/\sqrt\beta+\sqrt w\,m^{-d}R^2H\right)=o(1).
                                                                    \tag{DLGAP25}
\]
所得正是 \(u\) 给出的线性向量的模长。归一因子有正下端，\(\ell\) 有固定 Lipschitz 界且逐点下包原位统计量，故在 \(\mathcal E\) 上
\(F_*(u)\le T_D+o(1)\)。没有对位值本身作连续近似的逐点小误差断言。


### 6.2　真群上的平移

将 \(z\in\mathbb R^l\) 视作 \(\mathcal H\) 内三色两份的二形式 \(q\)，用 DLGAP20 取 \(b=a(q)\)。\(b\) 限在活动边，\(\|b\|_2\le R|z|\)。作
\[
        U'_e=g_i^{-1}\exp(b_e/\sqrt\beta)g_i U_e,\qquad
                         U'=\Phi_z U .                           \tag{DLGAP26}
\]
所有 \(g_i\) 均按旧场算。固定 \(z\) 后这是条件积 Haar 的保测双射。先依深度恢复树边，每根的旧前缀只用已恢复的树边和冻结边。非树边最后按已知左乘恢复。树中有活动边，因此不能把新场代入 \(\Phi_{-z}\) 当作逆。

记 \(S_D\) 为两盒内所有面作用之和，包括纯冻结面也无妨。对固定 \(B_1<\infty\)，一致于 \(|z|\le B_1 m^{3/2}\) 及 \(U\in\mathcal E\)，有
\[
 \begin{split}
 S_D(U')-S_D(U)&=\langle u(U),z\rangle+|z|^2/2+o(1),\\
 m^{3/2}|u(U')-u(U)-z|&=o(1).
 \end{split}                                                     \tag{DLGAP27}
\]
先在**旧**树架中读新场的 \(Z'\)。每边在此架中左乘 \(\exp(b_e/\sqrt\beta)\)，逐面展开
\(Z'=Z+q+E\)，把 \(q\) 嵌为纯虚四元数。线性系数相对平坦值的差至多 \(C_* RH/\sqrt\beta\)，二阶项逐面至多 \(C_*(\sum_{e\in p}|b_e|)^2/\sqrt\beta\)。每根最多入六面，故
\[
 \|E\|_2\le C_*(RH\|b\|_2+\|b\|_2^2)/\sqrt\beta
                   \le C_* R^2 H m^{3/2}/\sqrt\beta .
\]
作用为 \(\|Z\|_2^2/2\)，且 \(\langle Z,q\rangle=\langle u,z\rangle\)。由 DLGAP24，第一行误差至多 \((\|Z\|_2+|z|)\|E\|_2+\|E\|_2^2/2\)。为核第二行还须重算新树架。每条树路径长至多 \(4R\)，其乘积改变量至多 \(C_*\sqrt R\|b\|_2/\sqrt\beta\)。共轭变化乘 \(\|Z'\|_2\le C_* R^2 H\)，再加原 \(\|E\|_2\) 并乘 \(m^{3/2}\)。两行误差都可用
\(C_* R^4 m^7/\sqrt\beta=C_*w^4m^{11}/\sqrt\beta=o(1)\) 上控。没有在新场假定好面。

### 6.3　概率换元

固定 \(z\) 后 \(E_\mu\exp[-(S_D(\Phi_z U)-S_D(U))]=1\)。取单位向量 \(\theta\)，用 \(z=-s\theta,\ 0\le s\le B_1 m^{3/2}\) 得
\(\mu(\mathcal E,\langle u,\theta\rangle\ge s)\le e^{-s^2/2+o(1)}\)。
取球面的 \(1/2\) 网，至多 \(5^l\) 点，由不交小球的体积比较即可。取充分大固定 \(B_2\)，令 \(s=B_2m^{3/2}/2\) 得
\[
               \mu(\mathcal E,\ |u|>B_2m^{3/2})
                                     \le e^{-c_3m^3}.           \tag{DLGAP28}
\]

设 \(E_0\) 为 \(\mathcal E,\ T_D\le\kappa/2,\ |u|\le B_2m^{3/2}\) 的交。令 \(\varphi_l\) 为标准高斯密度。取固定 \(B_3>B_2\) 充分大，因 \(l\le C_dm^3\)，二阶矩给
\[
 \frac{\mu(E_0)}2
  \le \int_{|z|\le B_3m^{3/2}}\int
                1_{E_0}(U)\,\varphi_l(u(U)+z)\,d\mu(U)\,dz .
\]
先固定 \(z\) 再作 DLGAP26 换元。旧场的条件概率元等于
\(e^{S_D(U')-S_D(U)}d\mu(U')\)。在旧场属于 \(E_0\) 时，DLGAP27 第一行和高斯密度相消，第二行控制对数密度的改变量，得
\[
 \begin{split}
 e^{S_D(U')-S_D(U)}\varphi_l(u(U)+z)
            &\le e^{o(1)}\varphi_l(u(U')-z),\\
 F_*(u(U')-z)&\le\kappa
 \end{split}                                                     \tag{DLGAP29}
\]
其中末式由 DLGAP25、27 及 Lipschitz 界。于是放宽旧事件，只留末式的指标，并把 \(z\) 积到全空间。对每个 \(U'\) 积 \(z\) 正得 DLGAP22 的高斯坏概率。合 DLGAP28 证 DLGAP23。取 DLGAP27 中的常数时覆盖这里所用的两个固定半径。全程移的是原链接，条件配分常数无需估计。

## 7　坏盒由哪个底付款

记 \(\mathcal O\) 为全部盒的活动边以外的原键，\(C\) 是 \(\mathcal O\) 的函数。在 \(P^{[2]}\) 下，先按共同 \(C\) 抽两份 \(\mathcal O,\mathcal O'\)。再给这两份后，全部盒及两副本的活动边按各自原作用的条件律独立，因为没有一张面同时碰两盒，而共同条件在此步已由冻结值确定。把 DLGAP23 用在各盒的一对副本，得任意固定 \(\alpha>0\) 下
\[
 P^{[2]}\{\#\{D:\mathcal E_D,\ T_D\le\kappa/2\}\ge\alpha J
          \mid\mathcal O,\mathcal O'\}
                   \le 2^J e^{-c_2m^3\lceil\alpha J\rceil}.      \tag{DLGAP30}
\]

对 \(\mathcal E_D^c\) 必须另算。退回 \(P^{[2]}\) 后，任一副本单独的边缘**恰为普通圆 \(P\)**。此时任一预选的不同面表 \(\mathcal I\) 有
\[
 E_P \exp\left[\frac{\beta}{4}\sum_{p\in\mathcal I}|1-U_p|^2\right]
                     \le 4^{|\mathcal I|}.                       \tag{DLGAP31}
\]
[DX6](../physical-defect159/README.md) 在等系数 \(\beta\) 上取 \(a_f=1/2\) 给较强的 \(2^{3|\mathcal I|/2}\)。下面按其逐轴方法直接证明所用的较弱常数，避开特殊函数比值。只取 [DLG5](../physical-linklaw230/README.md) 的单面边缘不足以相乘。

**原圆多面矩的短证。** DLGAP31 左边为 \(Z[\mathcal I]/Z[\varnothing]\)，其中 \(Z[\mathcal I]\) 将所列面的强度降为 \(\beta/2\)。沿任一坐标轴切片，跨片单键核在 \(SU(2)=S^3\subset\mathbb R^4\) 上为
\[
 K_b(u,v)=e^{-b|u-v|^2/2}
       =\int e^{i\xi\cdot u}\overline{e^{i\xi\cdot v}}\,dN(0,bI_4)(\xi).
\]
这给正的迹类算子，因积分内为单位向量的秩一投影。半强度的高斯密度逐点至多原密度的 \(4\) 倍，所以 \(0\preceq K_{\beta/2}\preceq 4K_\beta\)。逐键张量积均与两端点规对片配置的同时作用交换，因左右乘单位四元数是正交变换。把切轴方向全部纵键积掉，恰在一侧对顶点群取平均，即乘以共同 Gauss 正交投影。保序后，若第 \(j\) 步有 \(a_j\) 个改权跨片面，其核 \(T_j\) 满足
\[
             0\preceq T_j\preceq4^{a_j}T,\qquad
       T_j=T^{1/2}R_jT^{1/2},\quad \|R_j\|\le4^{a_j},
\]
\(T\) 是原强度的共同跨片核。后一分解只须在 \({\rm ran}\,T^{1/2}\) 用
\(\langle T^{1/2}f,R_jT^{1/2}g\rangle=\langle f,T_jg\rangle\)
定义有界型再延拓，核空间给零。

片内乘法记 \(M_j\)，切轴周期 \(l\)，本步片内改权集合记 \(\mathcal I_j\)。对 \(Z[\mathcal I]=\operatorname{Tr}\prod_j M_jT_j\) 循环置换，再对 \(R_j\) 用算子范数，对 \(T^{1/2}M_j T^{1/2}\) 用 \(l\) 次 Schatten 范数。后者的 \(l\) 次幂是将 \(\mathcal I_j\) 沿轴重复 \(l\) 次的配分 \(Z[\mathcal I_j^\uparrow]\)。故
\[
             Z[\mathcal I]\le 4^{\sum_j a_j}
                                  \prod_j Z[\mathcal I_j^\uparrow]^{1/l}.
\]
剩余改权面均不含此轴。逐轴递归，每次复制数与根次抵消，且
\(\sum_j(a_j+|\mathcal I_j|)=|\mathcal I|\)。无改权面时只余原配分，得 DLGAP31。整个比较保留原周期、全部点规和同一概率 Haar。

**大面计数。** 若某一副本中有至少 \(\alpha J\) 个盒各自含大面，从 \(\lceil\alpha J\rceil\) 个盒各选一张见证，选出的面不同。此事概率至多
\[
               2^J\big(C_* R^4 e^{-H^2/4}\big)^{\lceil\alpha J\rceil}
                   \le e^{-c_\alpha Jm^4}.
\]
因 \(R\) 至多是 \(m\) 的固定幂。对另一副本各算一次再取并，不需两副本在未给 \(C\) 时独立。没有在任意 \(C\) 或冻结外部下声称 DLGAP31。

取 \(\alpha=\kappa/24\)。若上述三类坏事都不发生，至多 \(\kappa J/8\) 个盒的统计量可能低至 \(-1\)，其余均超过 \(\kappa/2\)。各盒读数数目相同，故
\[
             T\ge(1-\kappa/8)\kappa/2-\kappa/8>0 .
\]
合 DLGAP30 及两份大面账，因 \(Jm^3\asymp N\)，即证 DLGAP6。若去掉共同 \(C\) 改成两份无条件独立普通圆，只会控制无条件表的四次迹。例如 \(X=Y=C\) 为同一个公平位时，无条件四次迹为 \(1/2\)，给 \(C\) 后逐份为一。


## 8　公有标签、容许误差和物理边界

**标签由全部私种子选出。** 给 \(C\) 后先有独立种子，再从 \(M\) 条局部规则中任意选一条，可另用随机性。固定第 \(l\) 条直接运行的两栏律为 \(a_l\otimes b_l\)，最终的 \(q\) 逐格至多 \(\sum_l a_l\otimes b_l\)。不再假设给出所选标签后种子仍独立。由 DLGAP9，DLGAP1、2、11 中的 \(\sqrt M\) 换为 \(M\) 仍成立。特别地 \(\log M=o(N)\) 时指数级失败仍在。两个版本均允许使用实得 \(A\) 的任意函数，不把这个公共输入的位数计入 \(M\)。

**若只限平均香农熵。** 令标签为 \(J_0\)，可数，\(H_Q(J_0\mid C)\) 按真 \(C\) 和生成器抽签计算。保留条件概率至少 \(e^{-\gamma N}\) 的标签，每个 \(C\) 至多 \(e^{\gamma N}\) 个。余下的总质量平均至多 \(H_Q(J_0\mid C)/(\gamma N)\)，其亲和度贡献用 Cauchy。两种选法均有
\[
 E_C{\rm Aff}(P_C,Q_C)
 \le 2^{1/4}e^{(\gamma-c/8)N}
       +\sqrt{H_Q(J_0\mid C)/(\gamma N)}.                        \tag{DLGAP32}
\]
若 \(H_Q=o(N)\)，取固定 \(0<\gamma<c/8\) 即给亲和度趋零。单有这个前提一般不能要求线性分数或指数小的亲和度。就在目标位表上，给 \(C\) 后取
\[
        q=(1-1/N)\delta_{\boldsymbol0}+p/N .
\]
以 \(1/N\) 概率把按真 \(p\) 抽的一整对位串作标签，其余用单独空标签。给标签后输出确定，条件熵最多 \(\log2+2\log2\)。然而 \(\log(p/q)\le\log N\)，亲和度至少 \(1/\sqrt N\)。这个反查针对所保留的有限位表。它不需要将连续原场塞进有限标签。

**容许改动少量原键。** 设真表和生成表作任意耦合，保留同一真 \(C\)。对预定翻转掩码 \(\xi\in\{0,1\}^{2N}\)，\(q^\xi\) 仍满足 DLGAP3。耦合后两表恰差该掩码的条件概率至多 \(\sum\min(p,q^\xi)\le{\rm Aff}(p,q^\xi)\)。对所有至多 \(\theta N\) 个翻转取并，\(0<\theta<1\) 时得
\[
 \Pr\{\text{两表汉明距离}\le\theta N\}
 \le 2^{1/4}\sqrt M\,\exp[(2h_2(\theta/2)-c/8)N],                \tag{DLGAP33}
\]
\(h_2(a)=-a\log a-(1-a)\log(1-a)\)。掩码数的界由对每位取成功率 \(\theta/2\) 的独立概率，总质量至多一得到。若 \(\log M=o(N)\)，可取固定充分小的 \(\theta>0\)。因读数支撑不交，每根键至多影响一位。即使先逐场选任意点规，再让不超过 \(\theta N\) 根原键不同，成功概率也受此上端控制。事后选局部规则的版本照付 \(M\)。

**接回原问题。** 当 \(\log M=o(N)\) 时，DLGAP2 同时排除用这种生成器给 \(P(G\mid A)\) 或 \(P(G\mid A,S)\) 作小分数代用。若以同一 \(Q_A\) 比较这两者，由并集界，两份分数均超过 \(cN/8\) 的事件有概率 \(1-e^{-\Omega(N)}\)。即便分数有限，其差才是 [MTX1](../physical-mouth234/README.md) 的 \(L\)，两个下界相减不能得 \(L\) 的下界。这里也没有把 [DLG26–27](../physical-linklaw230/README.md) 的逐块小熵误差解释成全段局部生成。DLG 的规则读取纵键和上一底层，多个块依次生成时，前段种子可沿层传到远处。本题是同一缺段的**内部**两栏互信息，DLG1 是整墙对**外部**报告的条件互信息。

在三色非紧 Maxwell 对照上，DLGAP13–19 已给同样的短距离正协方差，且不涉及非阿贝尔作用。对原史，\(w/k\to0\)，支撑和空带均缩到零物理宽度。本文未给定正物理距离的结论，未证明统一低温预算、物理合取或任一新质量隙。

## 9　独立复算

从项目根运行

    OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-localgap236/check.py --lean

单独三文件可用

    VERIFIED_CORE=/path/to/VerifiedCore OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean

去掉 `--lean` 只需 Python 3、NumPy。Lean 使用 elan 与预编 Lean 4.32.0 Mathlib，也可给完整 `LEAN_PATH`。脚本只读，无联网，无其它轮次脚本输入，无结果文件。固定种子 23620261227。

| 位置 | 复算范围 |
| --- | --- |
| DLGAP4–5、13–17 | 40 组有理帐篷、消矩与整周期正交性，3,200 组净距，6 个实际四元数磁面词及逐点规变。5 张有限周期频表的 39,931 个频点，两个间距共 79,862 次，用直接离散求和与双尾周期核对算 |
| DLGAP18–19 | 9 组三色径向积分，12,288 组阈值下包络 |
| DLGAP20–21、24–29 | \(R=2,3,4\) 的 15 组开盒投影及提升，9,040 组三胞闭合、1,200 个内点调和与 18 组截断分部。24 次四维盒内三角换元、树架恢复和作用差，另查负平移误用 |
| DLGAP6–12、32 | 432 张条件四次迹和混合表，1,296 次分数尾，144 次真外部平均。64 个有理成对位卷积、63 个低熵反查及遗漏共同条件的二值反例 |
| DLGAP31 | 四元数八元群上两条平行键的 32 个 Gauss 投影后算子序和 160 次多层迹比较 |
| [Audit.lean](Audit.lean) | 35 条有限引理，含余项平方、径向协方差、双重 Cauchy、四次迹展开、混合根积、推前与分数单格界。警告按错，逐名核对只依赖 propext、Classical.choice、Quot.sound 的子集 |

帐篷和成对位卷积用有理数。频表、整周期正交性、四元数、矩阵、径向积分及随机有限表用浮点。周期核对算保留周期双尾，未拿有限频表代替 DLGAP14 的无限格积分。没有四维普通圆生产样本。一般格的积分、换元、集中和极限由正文推导，未作整链 Lean 形式化。
