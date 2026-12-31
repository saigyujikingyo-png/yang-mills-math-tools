# 第 265 轮　两向切口不对易时，交叉给定至少多捕获多少

2026-12-28，式号 CBR。[一墙分割 GRT29–32、42](../physical-grating262/README.md) · [两切口强极限 PVT41–45](../physical-pivot263/README.md) · [同轴两种首部 RFL1](../physical-glide264/README.md) · [保非负实现 LTN3](../physical-lantern263/README.md) · [复算](check.py) · [有限引理](Audit.lean)

在普通圆的同一张时间切片上，沿 \(x,y\) 各作一套单墙试验。各给定两道小窗，衡量两条余臂间的条件有限秩逼近，再缩窗。所得投影记为 \(P=C_x,\ Q=C_y\)。在任一正热根空间 \(H_\lambda\) 上，记

\[
 a_\lambda=\dim(\operatorname{ran}P_\lambda\cap\operatorname{ran}Q_\lambda),
 \qquad k_\lambda=\tfrac12\operatorname{rank}[P_\lambda,Q_\lambda].
                                                               \tag{CBR1}
\]

这里下标指限制。给定两方向的**全部**控制带后，把余下小格按列、按行、逐格分开，得到的条件有限秩闭包投影分别记为 \(R_x,R_y,D\)。横线指压到热空间，\(\operatorname{tr}_\lambda\) 只取该根的对角块迹。对任意固定正宽布局，

\[
 \boxed{\begin{aligned}
 \operatorname{tr}_\lambda\bar D&\ge a_\lambda+2k_\lambda,\\
 \operatorname{tr}_\lambda(\bar R_x-P)&\ge k_\lambda,\qquad
 \operatorname{tr}_\lambda(\bar R_y-Q)\ge k_\lambda .
 \end{aligned}}                                                   \tag{CBR2}
\]

半秩 \(k_\lambda\) 是整数。测列方向的新增时，\(X\) 至少两带，另一方向**给一条任意窄的正宽带就够**。把原本仅给 \(x\) 方向的同宽试验作为基线，缩掉 \(x\) 窗后，新增普通热迹的下极限至少为 \(\sum_\lambda e^{s\lambda}k_\lambda\)，因而至少为 \(2\|[P,Q]T_{s/2}\|_{\rm HS}^2\)。单横带也缩宽时有真正极限，它给出所有横向布局的最小下极限。下文还给出三轴版本、绝对值闭包的交空间下端，以及普通单墙概率上的多块条件信息检验。新增式号 CBR37–41 插在相应证明处。

§8 的二列例子同时取到 CBR2 的三处等号和热范数等号。两侧各有单臂实现，迹去公共控制后的两对私变量甚至可各自受 \(1+o(1)\) 倍的固定乘积态支配。该例只实现指定交叉布局。它没有实现 Wilson 的真实开核、连续移动和全部布局。

## 1　同一墙和换轴所需输入

沿 [PVT §1](../physical-pivot263/README.md) 的四维各向同性基本表示 \(SU(2)\) 普通 Wilson 圆。正键用概率 Haar，反边读逆，正向面各一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留真实时间键、点规、Gauss 普通全迹、全部动量通量及整数重数、指定支撑相和共同四体积扣除。单位为 \(2^j u_0\)。普通全尾 S1 有界支指标准空间 \((4,8,32)\) 的单位热概率满足
\(X_{\rm th}=(\sum_i p_i^2)^{-1}=O(1)\) 及
\(X_{\rm th}\sum_i p_i(X_{\rm th}p_i-1)^2=O(1)\)。
先定有限正长菜单、相容实际整步和严格余量，在共同晚外盒各取充分细格，按原限再升层，记为 \(*\)。同一组所用读数取共同保尾超滤。去掉固定秩限制、缩物理窗、增大信息门槛都后置。

**换轴条件。** 固定 \((t,x,y,z)=(s,L_x,L_y,L_z)\)，各长严格正。以下 Wilson 推论在所用正紧盒上具备 [ALS §1 的普通迹上端](../physical-aliastight249/README.md) 和 PVT 原证明的反射、斜切及开带输入下成立。具体要求同一裸史、同一共同扣除下，每只用到的外扩正紧盒内 \(1\le\mathcal Z\le C\)，包括换轴、加倍、辅助正方形及该精度所需的旁向周期。在 PVT 的旧坐标顺序中依次代入
\((x,t,y,z)\)、\((y,t,x,z)\)，第三轴再用 \((z,t,x,y)\)。这使 PVT 旧横向都成为本稿的 \(t\)，旧时间圆分别成为 \(x,y,z\)。两条旁轴保留各自真实周期，既不把不同截面的热向量作比较，也不用某一截面归首迹去代替跨盒上端。只掌握单一旁轴尺寸的输入时，换轴结论相应保留这些条件。RFL1 处理一对轴内的两种构造，不直接判断 \(C_x,C_y\) 的关系。

同一时间墙的原乘积底 \(L^2\) 有界列按二范趋零取商完备，记为 \(\mathcal W\)。热空间 \(\mathcal H\subset\mathcal W\) 是所有极限单位根严格正的列的闭张成。记 \(\pi\) 为其正交投影，\(\bar B=\pi B|_{\mathcal H}\)。用实空间，必要时复化。正热步写成

\[
 T_s=\sum_\lambda e^{s\lambda}\Pi_\lambda,\qquad
 H_\lambda=\Pi_\lambda\mathcal H,\quad n_\lambda=\dim H_\lambda,\qquad
 Z_s=\operatorname{Tr} T_s<\infty,\quad
 \operatorname{tr}_\lambda A=\operatorname{Tr}_{H_\lambda}
                        (\Pi_\lambda A|_{H_\lambda}).
                                                               \tag{CBR3}
\]

\(T_s\) 延拓到 \(\mathcal W\) 时在热空间以外取零。每根有限重，\(\lambda<-B\) 的迹尾由 \(e^{-sB/2}Z_{s/2}\) 控制。按 PVT41–45，\(P,Q\) 是 \(\mathcal H\) 上约化所有 \(\Pi_\lambda\) 的正交投影。单方向任一非平凡分割的固定正宽投影 \(A_X\) 满足

\[
 A_X Pv=Pv,\qquad
       \|(A_X-P)v\|_{\mathcal W}\longrightarrow0
                     \quad(v\in\mathcal H).                         \tag{CBR4}
\]

第二式令固定个数、中心彼此正距的窗各自缩宽，第一式不缩窗。\(A_Y,Q\) 同样。这里的强收敛包括热空间外的输出。

## 2　先扩充给定量，再压缩

\(X\) 是 \(x\) 圆上有限个闭控制带，各有固定正宽、相邻带间留正距，沿其余方向绕满。\(Y\) 同理。通常每轴至少两带。给定 \(X\cup Y\) 的完整记录 \(w\)，交叠部分及交线只算一次。原墙键按下述方式分配。带内和切面切向键给定，接入切面的法向键归相邻私空程，已由另一带给定的部分仍给定。余下记录 \(z_{ij}\) 按 \(x\) 第 \(i\) 条空程和 \(y\) 第 \(j\) 条空程相交分组，\(z\) 圆绕满。取整先保证所有严格包含和正余量。等价地先把两套单向变量表分别列出，再把任一表已给定者全给定。每个私小格都在两个原私空程之内。

给定 \(w\) 后，对私小格的分割 \(\mathcal A\) 取形如

\[
 f(w,z)=\sum_{\ell=1}^N c_\ell(w)
             \prod_{B\in\mathcal A} f_{B\ell}(w,z_B)              \tag{CBR5}
\]

的二范有界列，\(N\) 对格及记录一致有限，方向、系数可变。取其闭线性包的正交投影。按 GRT29，等价于各块固定维数的条件最佳捕获，先星限再让维数趋无穷。\(A_X\) 只给定 \(X\)，各 \(x\) 空程单独一组。加给 \(Y\) 后，\(R_x\) 按 \(i\) 分组，\(R_y\) 按 \(j\) 分组，\(D\) 按 \((i,j)\) 分组。于是

\[
 D=R_xR_y=R_yR_x,\qquad A_X\preceq R_x,\quad A_Y\preceq R_y,
 \qquad R_xP=P,\quad R_y Q=Q.                                    \tag{CBR6}
\]

第一式用 GRT30 的交分割。具体记两套单向表的私键集为 \(U_i^x,U_j^y\)，控制键集为 \(K_X,K_Y\)。给齐 \(K_X\cup K_Y\) 后，小格私键为 \(U_i^x\cap U_j^y\)，同列的不交并恰为 \(U_i^x\setminus K_Y\)。所以原列因子只须把新增给定量切片就仍按列分解，给出中间的第一项包含。按行同理。这一步不保证按列的乘积能按小格分解。末两式再用 CBR4，单带的对应分组投影直接为恒等。涉及不同空间的乘积如 \(R_xP\) 均把输出按原嵌入放回 \(\mathcal W\)。

取 \(B=R_x,R_y\) 或 \(D\)。在 \(X\) 的内部任选两个彼此正距的位置，允许同在一带，缩掉这两处的细窗，记仅给这两窗的两组投影为 \(A_\eta\)。每个最终小格在某一条细窗私空程内，原给定记录全部保留，故 [GRT42](../physical-grating262/README.md) 在 \(\mathcal W\) 给出 \([A_\eta,B]=0\)。此处允许原私空程中的不同小格在新分割中重组。GRT42 的证明只需私底的乘积结构。具体说，给定新增变量后，对每个原乘积因子按其与新分割的非空交块截取前 \(r\) 个左方向。结果仍按原分割分解，逐新记录又有统一有限分离秩。按首次未取的交块展开，与任何固定新分离秩 \(N\) 的向量配对，误差至多是两向量二范积乘 \(O(\sqrt{N/(r+1)})\)，常数只计交块数。嵌套取向量极限即得保持原闭包，再取伴随。这也说明从一维空程到矩形小格没有新增几何前提。

对 \(v,u\in\mathcal H\)，

\[
 \langle Pv,Bu\rangle
 =\lim_{\eta\downarrow0}\langle A_\eta v,Bu\rangle
 =\lim_{\eta\downarrow0}\langle v,B A_\eta u\rangle
 =\langle v,BPu\rangle .
\]
在 \(Y\) 内另作一次同样的嵌套比较，得到
\[
             [\bar B,P]=[\bar B,Q]=0.                              \tag{CBR7}
\]

这两次比较分别使用嵌套菜单。两只**单独**给定的投影 \(A_X,A_Y\) 一般没有嵌套关系。若 \(Y\) 只有一带，仍能在该带内选两点，先固定其正距离再各自缩窗。此时 \(R_y=I,D=R_x\)，CBR7 仍成立。若完全不给 \(Y\)，上述对 \(Q\) 的证明就缺少细窗。

**取一的向量。** 对全空间正交投影 \(B\)，
\[
 \bar B v=v\quad\Longrightarrow\quad
        \|(I-B)v\|^2=\|v\|^2-\langle v,\bar Bv\rangle=0 .          \tag{CBR8}
\]
CBR6–7 使 \(\bar R_x\) 固定 \(P Q\) 与 \(Q P\) 的像，前者用 \(\bar R_xP=P\)，后者再与 \(Q\) 对易。交换 \(x,y\) 得 \(\bar R_y\) 也固定两像。先用 CBR8 升回原空间，再用 CBR6，故
\[
       Dv=v\quad(v\in W),\qquad
       W=\overline{\operatorname{ran}PQ+\operatorname{ran}QP}.
                                                                    \tag{CBR9}
\]
全程未用 \(\bar D=\bar R_x\bar R_y\)。一般压缩既可能不对易，也可能混合热根。

## 3　逐根计数及热迹代价

在 \(H_\lambda\) 上暂略下标，\(K=PQ-QP\)，\(B_x=(I-P)QP\)，\(B_y=(I-Q)PQ\)。由
\[
 K=B_x^*-B_x,\qquad K(I-P)=B_x^*,\qquad KP=-B_x, \qquad
 \operatorname{ran}K=\operatorname{ran}B_x^*
                       \mathbin{\perp\!\oplus}\operatorname{ran}B_x
                                                                    \tag{CBR10}
\]
知 \(k=\operatorname{rank}B_x=\operatorname{rank}B_y\)。后二者在各自点投影的核中。又有
\[
 \begin{aligned}
 PK&=K(I-P),\qquad QK=K(I-Q),\\
 W_\lambda:=W\cap H_\lambda
    &=\operatorname{ran}(PQ)+\operatorname{ran}(QP)
      =\operatorname{ran}K\mathbin{\perp\!\oplus}
                   (\operatorname{ran}P\cap\operatorname{ran}Q).
 \end{aligned}                                                      \tag{CBR11}
\]
确实 \(K^*=-K\)，所以 \(\ker K=(\operatorname{ran}K)^\perp\)，两部分都约化 \(P,Q\)。在核上两者对易，乘积像恰是公共像。在像上两个乘积的差已张成该像。全热空间上 \(P,Q\) 都约化各根，故 CBR9 的闭包在每根正好给出有限维的和。

用 \(E_M\) 记到闭子空间 \(M\) 的正交投影，\(\mathcal K_x=\bigoplus_\lambda\operatorname{ran}B_{x,\lambda}\)，\(\mathcal K_y\) 同理，此处直和取闭。CBR6、8–11 给出算子序
\[
       \bar D\succeq E_W,\qquad
       \bar R_x\succeq P+E_{\mathcal K_x},\qquad
       \bar R_y\succeq Q+E_{\mathcal K_y}.                                 \tag{CBR12}
\]
理由是每只全空间投影都在相应右侧的像上取一。其中
\(M_x:=\operatorname{ran}P\mathbin{\perp\!\oplus}\mathcal K_x
      =\operatorname{ran}P+W\)，
\(M_y:=\operatorname{ran}Q\mathbin{\perp\!\oplus}\mathcal K_y
      =\operatorname{ran}Q+W\)。
CBR12 逐根取迹即证 CBR2。若 \(Y\) 只给一条带，则 \(D=R_x\) 的迹下端也可直接用 \(\operatorname{rank}P_\lambda+k_\lambda\)。

**两项余量。** 设 \(J=P\vee Q\) 为两像闭和的投影。全空间的 \(U=R_x+R_y-D\) 是正交投影，\(\bar U\succeq J\)。逐根有
\[
 \begin{split}
 \operatorname{tr}_\lambda(\bar R_x-P)+
 \operatorname{tr}_\lambda(\bar R_y-Q)-2k_\lambda
 &=\operatorname{tr}_\lambda(\bar D-E_W)
   +\operatorname{tr}_\lambda(\bar U-J).
 \end{split}                                                        \tag{CBR13}
\]
右端两项分别非负。等式用
\(\operatorname{tr}_\lambda J=\operatorname{rank}P_\lambda+\operatorname{rank}Q_\lambda-a_\lambda\)。
一般 \(P+Q\ne J+(P\wedge Q)\)。因此这一步只作迹比较。若两项新增同时恰为 \(k_\lambda\)，CBR12 中三只压缩在该根上分别就是右侧的投影，并且无跨根输出。因为三个非负差在该根上的对角块迹为零，故都消去该根。按 CBR8 及零期望时的对应结论，连热空间外也没有输出。

**实际多给一条带的差。** CBR15–17 和 CBR37 要求被测方向 \(X\) 的带数固定且至少为二，中心固定、彼此正距，横向 \(Y\) 至少有一条带。各次星限时带宽及相邻带间的余量严格为正。在同一正宽 \(X\) 上，定义
\[
 G_x(X,Y)=R_x(X,Y)-A_X,\qquad
 g_x(s;X,Y)=\operatorname{Tr}\big(\bar G_x(X,Y)\,T_s\big).
                                                                    \tag{CBR14}
\]
由 CBR6，\(G_x\) 在全空间本身为正交投影。对 \(v\in \mathcal K_x\)，有
\[
 \|(I-G_x)v\|=\|A_Xv\|\ \longrightarrow\ 0
                            \quad(\max\operatorname{width}X\downarrow0).
                                                                    \tag{CBR15}
\]
这个同一向量的结论对所有允许的 \(Y\) 同时成立。更定量地，对 \(\mathcal K_x\cap H_\lambda\) 的任一标准正交基 \(\mathcal B_\lambda\)，
\[
 \operatorname{tr}_\lambda\bar G_x
   \ge k_\lambda-\sum_{v\in\mathcal B_\lambda}\|A_Xv\|^2 .
                                                                    \tag{CBR16}
\]
固定 \(X\) 的带数、彼此分开的中心和取整口径。基线按每条余臂各成一组，与新增给定量后按列分组相配。按 CBR4 先过星限再缩物理宽度。每次 \(Y\) 只需在该次星限时有一条固定正宽真带，可以固定、随外层布局移动或一同缩宽。无须在零宽处定义给定量。逐根用 CBR16，先留有限根再增加，得
\[
 \boxed{\quad
 \liminf_{\max\operatorname{width}X\downarrow0} g_x(s;X,Y)
 \ \ge\ \sum_\lambda e^{s\lambda}k_\lambda
 \ \ge\ 2\|[P,Q]T_{s/2}\|_{\rm HS}^{\,2} .
 \quad}                                                            \tag{CBR17}
\]
交换两轴时要求 \(Y\) 至少两带，\(X\) 至少一带。若被测方向只有一带，例如 \(X\) 只有一带，则 \(A_X=R_x=I\)，实际新增恒零，CBR4 的非平凡分割极限不适用。这里的新增相对实际同宽的单向条件秩试验，CBR2 则直接相对点投影。两者只在非平凡分割缩窗后有相同的基线极限。

为证明后一界，在每根令 \(F=(P-Q)^2=P+Q-PQ-QP\)。展开得
\[
 K^*K=F(I-F),\qquad I-4K^*K=(I-2F)^2\succeq0 .                    \tag{CBR18}
\]
故 \(K^*K\) 至多有 \(2k\) 个非零根，每个至多 \(1/4\)。按 CBR3 乘热权即可。若在某一 \(s>0\) 测得 CBR17 左端严格小于 \(e^{s\lambda_*}\)，便排除了所有 \(\lambda\ge\lambda_*\) 上的不对易。左端为零时得到全热空间对易。逆向不成立，给定更多变量还可因别的原因增加捕获。上述结论不把对易加强为两投影相等。

**单横带的最小极限。** 记 \(\rho(X)\) 为最大带宽，\(Y_b(y)\) 为中心 \(y\)、宽 \(b>0\) 的单条横带。先固定中心，把 \(X\) 各宽和 \(b\) 独立缩小，记 \(R_x(X,Y_b(y))\) 与 \(A_X\) 的全墙强极限为 \(R_0(y),A_0\)。则
\[
\begin{aligned}
 g_*&:=\lim_{\rho(X),\,b\downarrow0}g_x(s;X,Y_b(y))
      =\operatorname{Tr}\big((\overline{R_0(y)}-P)T_s\big)\\
    &=\min_{Y(\cdot)}\ \liminf_{\rho(X)\downarrow0}g_x(s;X,Y(X))
      \ \ge\ \sum_\lambda e^{s\lambda}k_\lambda .
\end{aligned}                                                       \tag{CBR37}
\]
最小值遍取每次至少一条正宽带的横向布局。第一行的标量极限即使允许单带中心任意移动也相同。全墙强极限只按固定中心表述。

取相容的嵌套整步。扩大 \(X\) 各窗而保持中心及空程编号，或者扩大单横带，都是把原列的部分私键给定，所余私键仍按原列分组。因此缩窗时 \(R_x\) 按投影序递减，\(A_X\) 也递减。两者各自强趋其像的交投影。确实 \(E\preceq F\) 时 \(\|(F-E)v\|^2=\|Fv\|^2-\|Ev\|^2\)，沿递减布局得到强 Cauchy 性质。任意相容取整可用同中心、宽度各减半和加倍的嵌套布局从两侧夹住，严格余量在各自星限前即已固定。故这两个极限与缩小的相对速度无关。没有对差 \(G_x\) 要求单调。由 CBR4，\(A_0|_{\mathcal H}=P\)，按 CBR3 截短迹尾得到第一行。

沿 \(y\) 真平移把任一实际单带送到同样格步宽的参考位置，保持 \(A_X\) 和热步。取迹后可借上段的夹逼去掉参考位置的取整差异。对任意 \(Y(X)\)，从中截出一条严格内含、宽度至多 \(\rho(X)\) 的正宽子带。按同列包含，给齐 \(Y(X)\) 后的 \(g_x\) 至少为该子带的值。因而下极限至少为 \(g_*\)，用一条同时缩宽的横带便取到。最后用 CBR17。此处每次先过星限，未在原格上把横带换成一条线。

## 4　三轴同时给定

选两轴或三轴 \(i\in I\)，各轴至少两条正宽带，给齐所有控制。用 \(P_i=C_i\)，\(R_i\) 按第 \(i\) 个空程编号分组。每根上定义
\[
  M_{i,\lambda}=\operatorname{span}
   \{P_{j_1}\cdots P_{j_\ell}P_i v:
       \ell\ge0,\ j_\nu\in I,\ v\in H_\lambda\},
  \quad E_{i,\lambda}=E_{M_{i,\lambda}},\quad
  m_{i,\lambda}=\dim M_{i,\lambda}.                                \tag{CBR19}
\]
取长零字。由 \(\operatorname{ran}P_i\) 出发，反复把所有 \(P_j\) 的像加入当前子空间，维数一次不增即稳定。至多 \(n_\lambda\) 步足够。两轴时得到 §3 的 \(M_x,M_y\) 在该根上的限制。

每只 \(\bar R_i\) 都与所有点投影对易且固定 \(P_i\) 的像，所以按字长归纳，\(R_i\) 固定 \(M_{i,\lambda}\)。这些 \(M_{i,\lambda}\) 各自约化所有 \(P_j\)，于是 \(E_{i,\lambda}\) 也保持 \(M_{j,\lambda}\)，各 \(E_{i,\lambda}\) 彼此对易。按 GRT30，逐小格投影 \(D=\prod_i R_i\)。故
\[
 \boxed{\begin{aligned}
 \operatorname{tr}_\lambda(\bar R_i-P_i)
     &\ge m_{i,\lambda}-\operatorname{rank}P_{i,\lambda}\\
     &\ge\dim\sum_{j\ne i}\operatorname{ran}
         \big((I-P_i)P_jP_i|_{H_\lambda}\big)
       \ge \max_{j\ne i}\tfrac12\operatorname{rank}[P_{i,\lambda},P_{j,\lambda}],\\
 \operatorname{tr}_\lambda\bar D
     &\ge\dim\bigcap_i M_{i,\lambda}
       =\operatorname{Tr}_{H_\lambda}\prod_i E_{i,\lambda}.
 \end{aligned}}                                                     \tag{CBR20}
\]
给定任意非空子集的轴，保持原控制不变，对相应 \(R_i\) 的乘积也得到相应交空间。CBR14–17 的第一下端同样可换为各 \(m_{i,\lambda}-\operatorname{rank}P_{i,\lambda}\) 的热权和。若只要求这些对易、约化和固定像的代数条件，在每根取 \(R_i=E_{i,\lambda}\) 即同时达到各轴的第一下端和交空间下端。

三轴的交空间恰为所有含全体轴符号的字的像之和。一个方向直接由 CBR19。反向对每只 \(i\)，取长不超过 \(n_\lambda\) 的字 \(V\) 的有限和 \(\sum_V VP_iV^*\)，其像就是 \(M_{i,\lambda}\)。在其有限谱与零点上插值，得常数项为零的多项式给出 \(E_{i,\lambda}\)。展开三只投影之积即可。

**两个维数对照。** 在三维中取三条向量 \((1,1,0),(1,0,1),(0,1,1)\) 的直线投影。每对半秩为一，各 \(M_i\) 却都是三维，故单项新增至少二。反向取三个二维块，分别只开 \(xy,yz,zx\) 两个互成 \(45^\circ\) 的直线投影，第三只为零。每对半秩仍为一，三轴交空间却是零。不能把三对的半秩直接累加给三轴 \(D\)。两例只检查有限投影代数。

## 5　保非负性还能增加必要维数

### 5.1　取绝对值仍被固定

回到实空间。任一 CBR5 的闭包对逐点绝对值封闭。给每个块取纤维正交基，把一致分离秩至多 \(N\) 的截面写成
\(\langle c(w),u_1(w,z_1)\otimes\cdots\otimes u_h(w,z_h)\rangle\)，
每个基行 \(u_i\) 长至多 \(N\)，不足补零。可测基可用逐纤维正交化取得。此时
\(\|c(w)\|=\|f_w\|_2,\ \int\|u_i\|^2\,dz_i\le N\)。
把各单位行方向按直径至多 \(\delta\) 的有限小箱换成代表，保留行长，零行任取。所得式取绝对值，逐个箱组合展开仍是 CBR5 的有限和。误差二范至多
\(h\delta N^{h/2}\|f\|_2\)，由各单位方向的张积逐项相减可得。先固定 \(\delta,N\) 过星限，再缩箱。故 \(R_i,D\) 的像对绝对值封闭，投影保持函数非负。后一结论也可用非负输入投影值的绝对值不会增大残差来证。

普通热空间本身对绝对值封闭。事实上 \(\pi\) 是正热步在 \(s\downarrow0\) 时的强极限，故保非负。对 \(v=\pi v\)，有
\(|v|\le\pi|v|\) 且 \(\|\pi|v|\|\le\|v\|\)，从而 \(\pi|v|=|v|\)。在原格实 \(L^2\) 取正部及绝对值都是二范连续的，以上序运算可在商空间逐项做。按 CBR4，点投影也保非负。

若 \(V\subset\mathcal H\) 是被 \(B=R_i\) 或 \(D\) 逐向量固定的实子空间，则 \(|v|\) 及各 \(P_jv\) 也被 \(B\) 固定。后者用 CBR7–8。以 \(\mathfrak L(V)\) 记把线性组合、绝对值及所有这些点投影反复作用后取闭包。两轴时特别有

\[
 \bar D\succeq E_{\mathfrak L(W)},\qquad
 \bar R_i\succeq E_{\mathfrak L(M_i)},\qquad
 \operatorname{Tr}(\bar D T_s)
    \ge\sum_\lambda e^{s\lambda}
                 \operatorname{tr}_\lambda E_{\mathfrak L(W)} .
                                                                    \tag{CBR21}
\]
三轴用 CBR20 给出的相应子空间的热直和。一般绝对值会混合热根，CBR21 右端保留真实对角块迹。

**先分别闭合再取交。** 两轴时还有
\[
 \bar D \succeq E_{\mathfrak L(M_x)\cap\mathfrak L(M_y)}
            \succeq E_{\mathfrak L(W)} .                            \tag{CBR38}
\]
前一式因 \(R_x,R_y\) 在全墙分别固定两只闭包，故 \(D\) 固定它们的交。后一式用 \(W\subset M_x,M_y\) 和闭包的单调性。三轴可对任意非空轴集 \(J\) 用 \(\prod_{i\in J}R_i\) 与 \(\bigcap_{i\in J}\mathfrak L(M_i)\)，控制量保持不变。

### 5.2　有非负正交基时的逐根算法

当某根有一组非负标准正交基 \(\xi_1,\dots,\xi_n\)，它们支撑两两不交，绝对值在该基中逐坐标计算。尤其可用于 [PVT §10.3](../physical-pivot263/README.md) 的首列。一般首根也有这样的基。把 \(T_s\) 除以首值 \(e^{s\lambda_{\max}}\) 后送 \(s\to\infty\)，首根投影保非负，故其有限维像是实向量格。为说明基的存在，取单位正向量 \(u\) 生成正锥的一条极端射线。可用任一基各向量绝对值之和作严格正泛函，切出紧凸底后取极点。对 \(v\ge0\) 令 \(c=\max\{t\ge0:tu\le v\}\)。则 \(u\wedge(v-cu)=0\)，否则由极端性其交为 \(u\) 的正倍数，与 \(c\) 最大矛盾。这里 \(\wedge\) 指逐点极小。不交推出正交，故 \(c=\langle u,v\rangle\)。与 \(u\) 正交的实向量，其正负部也与 \(u\) 正交，否则两者都支配同一个 \(u\) 的正倍数。对正交补归纳即得。

给定子空间 \(V\) 的任一基作列，去掉全零行，余行按**正倍数**分组。只闭合线性组合和绝对值，得到的维数恰为组数。上端因比例关系仍在。下端对每一组取代表行 \(i\)，对每一异组代表 \(j\) 选 \(v\in V\) 使 \(v_i=1,v_j\le0\)。两行独立可令 \(v_j=0\)，负比例时自动成立。取这些向量的正部，再取逐点极小，便只留下本组。只有一组时取任一在 \(i\) 处为一的向量的正部。最后把各 \(P_j\) 的像加入，依次重复至维数稳定。这样得到 CBR21 在本根内单独可证的整数下端。

**CBR38 可以严格加强。** 在四维非负坐标中取 \(a=3/5,\ b=4/5\)。令 \(P\) 投到 \((a,b,0,0),(0,0,b,a)\) 张成的空间，\(Q\) 投到 \((b,0,a,0),(0,a,0,b)\) 张成的空间。两对标准正交列的重叠阵全为 \(ab\)，唯一非零奇异值 \(2ab<1\)。故 \(a_\lambda=0,\ k_\lambda=1\)。两对各自的列和张成 \(W\)，恰为在 \(\{1,4\},\{2,3\}\) 各组内常值的二维空间。它已对 \(P,Q\) 和绝对值封闭。给 \(W\) 加入 \(P\) 的第一列后，这两组内部都分开，换成 \(Q\) 的第一列亦然。故两只 \(\mathfrak L(M_i)\) 各为四维，交空间下端从二升到四。本例只检验有限维投影。

**半秩恒一的对照。** 给 \(d\ge2\)，\(t_i=-1+2(i-1)/(d-1)\)，在 \(d\times d\) 个坐标上令
\[
 h_{ij}=\sqrt{1+t_i t_j/2}.
\]
取 \(P,Q\) 分别投到 \(h\) 的各行限制、各列限制的张成空间，各行各列二范都是 \(\sqrt d\)。交像为 \(\mathbb Rh\)，两组归一基的重叠阵为 \((1+t_i t_j/2)_{ij}/d\)，秩为二。具体有
\[
 \begin{gathered}
 W=\operatorname{span}\{h,\ (t_i h_{ij})_{ij},\ (t_j h_{ij})_{ij}\},
 \qquad a=1,\quad k=1,\\
 \dim\mathfrak L(W)=d^2,\qquad
       \operatorname{tr}\bar D\ge d^2,\quad
       \operatorname{tr}(\bar R_x-P),\
       \operatorname{tr}(\bar R_y-Q)\ge d^2-d .
 \end{gathered}                                                      \tag{CBR22}
\]
最后一行指这组矩阵若出现在有非负基的该根上，交叉投影必须付的量。因为三列的各行比值为 \((1,t_i,t_j)\)，正比例组已全分开。这是一个有限维检验，未断言这样的根能在 Wilson 普通圆上出现。

## 6　普通墙概率上的多块条件信息检验

以下给出无需先算奇异向量的一条必要条件。用 [PVT51–53](../physical-pivot263/README.md) 的同一格普通单墙概率 \(p_k(q)=T_{s,k}(q,q)/Z_{s,k}\)，对角用实际两半热步定义。任选一个上述分组投影 \(B\)。把私块分成 \(h\ge2\) 组，在第 \(i\) 组内保留变量 \(z_i\)，允许只留一部分。其余全部墙记录合记为 \(w\)，包括原控制。各私块至多向一组提供变量。以自然对数计

\[
 I_h(w,z)=\log\frac{p_k(z_1,\ldots,z_h\mid w)}
                         {\prod_{i=1}^h p_k(z_i\mid w)},\qquad
 z_{\rm low}(v)=\lim_{M\to\infty}\lim_*
                    \|1_{\{I_h\le M\}}v_k\|^2 .
                                                                    \tag{CBR23}
\]

零概率截面任定。\(v_k\) 为 \(v\in\mathcal H\) 的格代表。则
\[
 \|Bv\|^2\le z_{\rm low}(v),\qquad
 Z_s\lim_{M\to\infty}\lim_* \Pr_{p_k}(I_h>M)
        \le \operatorname{Tr}\big((I-\bar B)T_s\big).
                                                                    \tag{CBR24}
\]
这只控制按所列次序的高尾概率，不给平均信息的一致上端。

**证明。** 先把每格热步按本格首根归一，记为 \(\widehat T\)，迹记 \(\widehat Z\)，概率 \(p_k\) 不变。对 \(v=\widehat T_{s/2}u\)，取真实半步代表，有
\(|v_k(q)|\le\|u_k\|\sqrt{\widehat Z_{s,k}p_k(q)}\)。
若奇步则用较长的一半，其加倍对角比原对角多一正收缩，因而仍有此界。令 \(F\) 为 CBR5 统一分离秩至多 \(N\) 的试列。在新给定的 \(w\) 下切片、合块，秩上端仍为 \(N\)。

给定 \(w\)，以下将 \(F_k(w,\cdot)\) 暂记为 \(f\)，联合条件密度记为 \(p\)，各边缘记为 \(p_i\)。先假设 \(f\ne0\)。对 \(i<h\)，取展平 \(z_i:z_{\ne i}\) 的左像标准正交基 \(e_{ia}\)，记维数为 \(r_i\le N\)。置
\[
 L_i(z_i)=\sum_{a=1}^{r_i}|e_{ia}(z_i)|^2\quad(i<h),\qquad
 L_h(z_h)=\int |f(z_1,\ldots,z_h)|^2\,dz_1\cdots dz_{h-1}.
\]
最后一块保留整个系数向量的平方范数，故 \(\int L_i=r_i\ (i<h),\ \int L_h=\|f\|_2^2\)。确实，几乎处处固定 \(z_h\)，按前 \(h-1\) 组基的张积展开 \(f(\cdot,z_h)\)，系数平方和为 \(L_h(z_h)\)。逐点 Cauchy 给 \(|f|^2\le\prod_i L_i\)。

置 \(d=2(h-1)\)。在 \(I_h>M\) 上，先用 \(e^M\prod_i p_i<p\)，再用上述逐点估计，得
\[
 \sqrt p\,|f|\le e^{-M/d}
     (|f|^2)^{(h-2)/d}\prod_{i=1}^h
                \left(\frac{p L_i}{p_i}\right)^{1/d}.
\]
边缘为零处相关商取零，仅在 \(p>0\) 处需要比较。对 \(h=2\) 省去幂为零的因子。各权重的和为一，且 \(\int p L_i/p_i\le\int L_i\)。Hölder 因此给
\[
 \int_{\{I_h>M\}}\!\!\sqrt p\,|f|\,dz
 \le e^{-M/d}\|f\|_2\left(\prod_{i<h}r_i\right)^{1/d}
 \le e^{-M/d}\sqrt N\,\|f\|_2 .                                    \tag{CBR39}
\]
零截面直接成立。任一块都可以作最后一块，故可略去最大的展平秩。上式直接控制绝对配对，允许在高区内再任意删点。乘回 \(\|u_k\|\sqrt{\widehat Z_{s,k}p_k(w)}\)，对 \(w\) 用 Cauchy 即得
\[
 \left|\langle 1_{\{I_h>M\}}v_k,F_k\rangle\right|
 \le e^{-M/(2(h-1))}
       \sqrt{N\widehat Z_{s,k}}\,\|u_k\|\|F_k\| .                 \tag{CBR25}
\]

CBR39 的常数一在有限表上不能再减。取 \(q\) 个等权对角点 \(z_1=\cdots=z_h\)，令 \(f=\sqrt p,\ N=q\)。对角点上 \(I_h=(h-1)\log q\)，门槛从下趋近该值时，左端恒为一，右端趋于一。

固定 \(F,N\) 先过星限，再增 \(M\)，由 CBR25 高区配对消失。热步像稠密，事件截取为收缩，故对全部 \(v\) 成立。低区用 Cauchy 后才在闭包中取上确界，得 CBR24 第一式。第二式把普通热对角先按有限个热根展开，余项用 CBR3 的迹尾，再乘回共同扣除下的首值。

**可否证的形式。** 记 \(\mathfrak p_h=\lim_{M\to\infty}\lim_*\Pr_{p_k}(I_h>M)\)。当 \(z_i\) 来自不同列组时，即使只有一条横向给定带，也有
\[
  Z_s\mathfrak p_h\le
   \sum_\lambda e^{s\lambda}
       (n_\lambda-\operatorname{rank}P_\lambda-k_\lambda).
                                                                    \tag{CBR26}
\]
当按行检验时换成 \(Q\)。两轴至少各两带，若按不同格组检验，右端括号可取 \(n_\lambda-a_\lambda-2k_\lambda\)。在有 §5 整数加强的根上再减去增加的维数。CBR26 所用 \(w\) 必须给齐全部横带，不能把未给横带时同一对变量的信息代入。

**把信息尾限制到更小的热空间。** 对 \((B,V)=(R_x,M_x),(R_y,M_y),(D,W)\)，在实热空间内取闭序理想
\[
 \mathcal I(V)=\overline{\{f\in\mathcal H:\ |f|\le u
                             \text{ 对某个 }u\in V,\ u\ge0\}} .
\]
取闭包后仍然可以向下支配。若 \(|f|\le|g|\)，用定义中的 \(g_n\to g\)，则
\((f^+\wedge |g_n|)-(f^-\wedge |g_n|)\to f\)，每项受 \(|g_n|\) 支配。\(V\) 由保非负的投影字的像张成，输入拆成正负部即知 \(V\) 中的非负向量线性张成稠密，故 \(V\subseteq\mathcal I(V)\)。每个 \(T_d\ (d>0)\) 和 \(P,Q\) 都保非负且保持 \(V\)。对这些算子 \(S\) 有 \(|Sf|\le S|f|\le Su\)，所以 \(\mathcal I(V)\) 约化它们，特别约化各热根。

由 CBR24，\(u\in V\) 在高区的平方质量迭代趋零。逐点支配把这一点传给 \(|f|\le u\) 的向量。对商空间的序关系也成立，因为可取 \(u\) 的非负代表 \(u_k\)，再把 \(f\) 的代表逐格截到 \([-u_k,u_k]\) 而只改动二范趋零的量。再由截事件的收缩性传到闭包。按根选适应该理想的基，照 CBR24 展开热对角，得
\[
 \boxed{\quad Z_s\mathfrak p_h
    \le \operatorname{Tr}\big((I-E_{\mathcal I(V)})T_s\big)
    =\sum_\lambda e^{s\lambda}
            \big(n_\lambda-\dim(\mathcal I(V)\cap H_\lambda)\big).\quad}
                                                                    \tag{CBR40}
\]
这里每一根都扣除整数维数，无须绝对值保持激发根。该理想包含 \(\mathfrak L(V)\)。CBR40 限制信息尾，未证明 \(B\) 固定整个理想。单横带时 \(D=R_x\) 可直接用 \(M_x\)。

两轴还有 \(\mathcal I(W)=\mathcal I(M_x)\cap\mathcal I(M_y)\)，故在 \(D\) 的信息尾上也涵盖 CBR38 的交空间。只需证右侧扣掉 \(\mathcal I(W)\) 的正交部分 \(K\) 为零。闭序理想的正交补仍是序理想。确实，\(v\) 与该理想正交且 \(u\) 在理想内非负时，\(v^+\wedge u\) 在理想内，和 \(v\) 的内积至少为自身二范平方，故为零。换成 \(-v\) 即得两部分都与 \(u\) 不交。于是 \(K\) 也是序理想且约化 \(P,Q\)。若 \(0\ne v\in K,\ v\ge0\)，则 \(v\) 不可能与 \(M_x\) 正交，否则它与 \(M_x\) 的全部非负向量不交，因而与 \(\mathcal I(M_x)\) 正交。由 \(M_x=\operatorname{ran}P+W,\ v\perp W\) 知 \(Pv\ne0\)。同理 \(Pv\) 是 \(K\) 内非零非负向量，故 \(QPv\ne0\)，但 \(QPv\in W\cap K=\{0\}\)，矛盾。

**一个激发根的严格改进。** 取二幂 \(n\to\infty\)，两个私变量的字母数各 \(2n\)。在计数底的左上 \(n\times n\) 块放
\[
 h_0=\mathbf1\mathbf1^*/n,\qquad
 f=(H_{n/2}\otimes\begin{pmatrix}1&-1\\-1&1\end{pmatrix})/n,
\]
其中 \(H_m\) 是由 \(H_1=(1)\) 与 \(\left(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\right)\) 反复张积的符号阵。右下块放 \(g=I_n/\sqrt n\)，各自其余位置补零。三只向量标准正交，热步取
\(T_s=|h_0\rangle\langle h_0|+e^{-s}|f\rangle\langle f|+e^{-2s}|g\rangle\langle g|\)。
因 \(|f|=h_0\)，它保非负。把两个字母放在不同列、同一行，所有控制及其余记录平凡。\(f,g\) 的算子范分别为 \(\sqrt{2/n},1/\sqrt n\)，所以这个固定布局和同中心缩窗的两组条件秩极限只捕获 \(h_0\)，按行全捕获。于是 \(V=M_x=\mathbb Rh_0,\ \mathcal I(V)=\operatorname{span}\{h_0,f\}\)。普通对角的两块质量为 \((1+e^{-s})/Z_s,e^{-2s}/Z_s\)。在这两块上，信息分别恒为 \(\log(Z_s/(1+e^{-s}))\) 和 \(\log(nZ_s/e^{-2s})\)，故
\[
       Z_s\mathfrak p_2=e^{-2s}<e^{-s}+e^{-2s}
                             =\operatorname{Tr}((I-\bar R_x)T_s).    \tag{CBR41}
\]
CBR40 在此取等，且 \(f\) 在理想内却不被 \(R_x\) 固定。这是指定布局上的有限表极限。

## 7　两处逆推的反向对照

**先压再乘。** 在二维热空间取 \(u=(1,1)/\sqrt2\)，令
\[
   F_{10}=\tfrac12 e_1e_1^*,\qquad F_{01}=\tfrac12 uu^*,\qquad
   F_{00}=I-F_{10}-F_{01}\succeq0 .
\]
用 \(v\mapsto(\sqrt{F_{10}}v,\sqrt{F_{01}}v,\sqrt{F_{00}}v)\) 等距嵌入三份直和。取 \(R_x,R_y\) 为第一、二份的投影，则 \(D=0\)，而 \(\bar R_x\bar R_y=F_{10}F_{01}\ne0\)，两压缩也不对易。给热步 \(\operatorname{diag}(1,e^{-s})\)，第二只压缩还跨热根。取 \(P=Q=0\) 满足 CBR6 末两式和 CBR7。这里仅检验投影代数。

**新增捕获量与不对易。** 在下节的布局上，给 \(a,b,r,s'\) 各 \(q\) 个字母，热空间取下列单位向量张成的直线
\[
           q^{-1}\sum_{i,j=1}^q |i,i,j,j\rangle.
\]
两次单向给定后各剩一个有 \(q\) 个相等奇异值的归一对角核。先过 \(q\to\infty\) 再升秩，有 \(P=Q=0\)，加给另一套控制后全捕获。故 \(g_x=g_y=1\) 仍可对易。此例也说明 CBR17 只给出一个方向的判据。

## 8　同时取等的指定交叉布局

### 8.1　四个记录与热步

固定两条 \(X\) 带与两条 \(Y\) 带。把 \(a,b\) 放在 \(Y\setminus X\) 中的两条不同 \(x\) 余臂，把 \(r,s'\) 放在 \(X\setminus Y\) 中的两条不同 \(y\) 余臂。这里用 \(s'\) 表示第四个记录，以免与热长 \(s\) 混淆。前一对可都放在同一条 \(Y\) 带，后一对可都在同一条 \(X\) 带。可把记录放在所用带的中线上，保留同中心的缩窗。其余私小格只取一维。仅给 \(X\) 就是给 \(r,s'\) 分 \(a:b\)，仅给 \(Y\) 就是给 \(a,b\) 分 \(r:s'\)。联合给齐后所有变量都已知。§8.4 再向一处交叠区加公共记录。

取 \(q=2^n,\ d=2^m\)，独立均匀取
\(h\in\mathbb F_2^m\)（含零）、
\(g\in\mathbb F_2^m\setminus\{0\}\)、
\(t\in\mathbb F_2\)、
\(\Lambda=(u,v)\in\mathbb F_q\times\mathbb F_q^m\)。
\(\Lambda\) 是字母，和对数热根无关。用自然的二元系数作用，置
\[
 \begin{aligned}
 a=b&=\Lambda,\qquad r=(h,v+hu),\qquad
 s'=(g,t,g\cdot v+tu),\\
 \delta&=t+h\cdot g\in\mathbb F_2,\qquad
 N_0=2d(d-1)q^{m+1}.
 \end{aligned}                                                       \tag{CBR27}
\]
\((a,b,r,s')\) 恢复了全部源字母，故 \(N_0\) 个坐标互异。用计数底的正交坐标向量，令
\[
 F=N_0^{-1/2}\sum |a,b,r,s'\rangle,\qquad
 \Phi=(-1)^\delta F,\qquad \xi_j=\sqrt2\,1_{\{\delta=j\}}F .
                                                                    \tag{CBR28}
\]
\(t\) 使两种标记等重。\((\xi_1,\xi_0)\) 是支撑不交的非负标准正交对，
\(F=(\xi_1+\xi_0)/\sqrt2,\ \Phi=(\xi_0-\xi_1)/\sqrt2\)。每个正热长的热步取这两列张成空间的正交投影。它自身保非负、半群律成立，热根只有 \(\lambda=0\)，重数二。单位热概率为两个 \(1/2\)，只就数表而言有 \(X_{\rm th}=2\) 且 S1 的另一量为零。固定秩时先令 \(m,n\) 都趋无穷，再升秩。

### 8.2　分别给定两方向

**给 \(r,s'\)。** 记 \(y=v+hu,\ z=g\cdot v+tu\)，则
\[
               z+g\cdot y=(t+h\cdot g)u=\delta u .                \tag{CBR29}
\]
\(\delta=1\) 时唯一确定 \(u,v\)。\(\delta=0\) 时每个非空纤维有 \(q\) 个不同的 \(\Lambda\)，两边按 \(a=b\) 对齐。该纤维的归一核为 \(I_q/\sqrt q\)，前 \(N\) 个方向捕获平方为 \(\min(1,N/q)\)。这些量与非空纤维的概率无关。故 \(\xi_1\) 全在条件秩一类，\(\xi_0\) 与任何固定秩类正交于极限。\(x\) 向的单臂实现可以在任一侧用控制乘子 \(1_{\{\delta=1\}}\) 乘恒等。

**给 \(a,b\)。** 非空时 \(\Lambda\) 固定，\(r\) 的 \(d\) 个有效标签分别对应 \(h\)，\(s'\) 的 \(2(d-1)\) 个有效标签分别对应 \((g,t)\)。按条件二范归一，\(F\) 是两边单位常向量的外积。记 \(\Phi\) 的同一归一条件阵为
\[
 H_{h,(g,t)}=\frac{(-1)^{t+h\cdot g}}{\sqrt{2d(d-1)}} ,\qquad
 H H^*=\frac{I-\mathbf1\mathbf1^*/d}{d-1}.                        \tag{CBR30}
\]
逐行对 \(t\) 求和为零，逐列对 \(h\) 求和为零，因为 \(g\ne0\)。两不同行对 \(g\ne0\) 的特征标和为 \(-1\)，得 Gram 式。算子范恰为 \(1/\sqrt{d-1}\)，前 \(N\) 个方向捕获平方为 \(\min(1,N/(d-1))\)。故 \(F\) 全保留而 \(\Phi\) 全失去。投到任一侧有效标签上的单位常向量直线、另一侧留恒等，就在整个热空间强实现该投影。两方向实现都可以保持非负。

在 \((\xi_1,\xi_0)\) 中，
\[
 P=\begin{pmatrix}1&0\\0&0\end{pmatrix},\qquad
 Q=\frac12\begin{pmatrix}1&1\\1&1\end{pmatrix},\qquad
 [P,Q]=\frac12\begin{pmatrix}0&1\\-1&0\end{pmatrix}.
                                                                    \tag{CBR31}
\]
两套控制同时给定时 \(D=R_x=R_y=I\)。故 \(a_0=0,\ k_0=1\)，
\[
 \operatorname{tr}_0\bar D=2,\qquad
 g_x=g_y=1=2\|[P,Q]T_{s/2}\|_{\rm HS}^2 .                          \tag{CBR32}
\]
这也给出 \(\operatorname{tr}_0(P+Q)=2\)，但 \(P+Q\ne I\) 的 CBR13 对照。普通对角概率为 \(F^2\)，只给 \(r,s'\) 时条件信息是 \(0,\log q\) 各半，加入另一带后所有私变量平凡。这说明为什么 CBR26 的给定量必须写清。

### 8.3　同一布局可取任意非直角、非零主角

换一张关联表。令 \(d\ge2,\ 1\le b_0<d,\ p=b_0/d\)，取 \(h=e_i\) 在 \(d\) 个坐标向量上均匀，\(g\) 在全部 \(b_0\) 元子集的指标向量上均匀，\(t=0\)。把 \(v\) 的长度改为 \(d\)，其余保持 CBR27 的编码式。记 \(\ell=\binom d{b_0}\)，\(F\) 按实际的 \(d\ell q^{d+1}\) 个不同坐标归一。此时 \(\delta=1_{\{i\in g\}}\)，定义
\[
 \xi_1=1_{\{\delta=1\}}F/\sqrt p,\quad
 \xi_0=1_{\{\delta=0\}}F/\sqrt{1-p},\qquad
 \Phi=\frac{p-\delta}{\sqrt{p(1-p)}}\,F .
\]
CBR29 及 \(x\) 的两种纤维不变。给定 \(\Lambda\)，关联表 \(\delta\) 的各行各列均值都是 \(p\)，两不同行的协方差为
\[
       \frac{b_0(b_0-1)}{d(d-1)}-p^2=-\frac{p(1-p)}{d-1}.
\]
故归一条件阵 \((p-\delta)/\sqrt{d\ell p(1-p)}\) 仍有 CBR30 的 Gram 阵。令 \(d,q\to\infty,\ b_0/d\to p_*\in(0,1)\)，得到
\[
 Q=\begin{pmatrix}
      p_* &\sqrt{p_*(1-p_*)}\\
      \sqrt{p_*(1-p_*)}&1-p_*
    \end{pmatrix},\qquad
 a_0=0,\quad k_0=1,\qquad
 2\|[P,Q]\|_{\rm HS}^2=4p_*(1-p_*).                               \tag{CBR33}
\]
仍同时取到三个秩下端。主角 \(\arccos\sqrt{p_*}\) 可任取。热范数下端只在 \(p_*=1/2\) 时也取等，接近端点时它比半秩小得多。

### 8.4　共同置换与固定乘积态

对 CBR27 的四个字母表，额外在 \(X\cap Y\) 给共同记录 \(w\)，其值为四个独立均匀置换。对每只向量 \(v\) 做同一个等距嵌入
\[
    Jv=|\mathcal G|^{-1/2}
          \sum_{w\in\mathcal G}|w\rangle\otimes
       (U_a(w)\otimes U_b(w)\otimes U_r(w)\otimes U_{s'}(w))\,v,
                                                                    \tag{CBR34}
\]
其中 \(\mathcal G\) 为四个对称群的直积。热步相应取两条嵌入列的正交投影。给定 \(w\) 后各侧可逆重标号，故两种条件秩、强实现及 CBR31–32 都不变。下面只在**迹去 \(w\) 和另一对字母**后谈约化态。

对 \(N\) 个字母记 \(E_N=\mathbf1\mathbf1^*/N,\ F_N=I-E_N\)，令
\[
       \sigma_N(c)=\frac{c E_N+F_N/(N-1)}{1+c}\qquad(c>0).
\]
一对尺寸 \(N,M\) 的字母独立置换平均后，任何单位迹态都是 \(E_N,F_N/(N-1)\) 和 \(E_M,F_M/(M-1)\) 四种张积的凸组合，系数为原态在相应两只投影积上的质量。确实逐个字母平均后，对角元相等、非对角元相等，所得阵在 \(E_N,F_N\) 上为常数，取迹还原两个质量。对另一字母再做一次。

若在另一对字母的每个非空截面上，两侧使用的支撑大小分别至多为整表的 \(\alpha,\gamma\) 倍，则四种质量按 \(EE,EF,FE,FF\) 的顺序至多为
\(\alpha\gamma,\alpha,\gamma,1\)。对每一截面，常向量投影在该侧支撑上的限制的算子范平方至多为对应比例，两侧都投时相乘。再把截面质量加总。于是对整个热二平面上任一单位向量，甚至任一混合态，约化态统一满足
\[
       \rho_{12}\preceq
           (1+\alpha)(1+\gamma)\,
                    \sigma_N(\alpha)\otimes\sigma_M(\gamma).
                                                                    \tag{CBR35}
\]
这些支配态只随字母表及所取比例改变，与热向量及置换值无关。

给 \(r,s'\)，\(a,b\) 各至多用 \(q\) 个字母，总数各 \(q^{m+1}\)。给 \(a,b\)，\(r,s'\) 分别至多用 \(d,2(d-1)\) 个字母，总数分别为 \(dq^m,2(d-1)q\)。因此
\[
 \begin{array}{c|cc|c}
   \text{约化对}&\alpha&\gamma&\text{乘积态前的常数}\\ \hline
   a,b&q^{-m}&q^{-m}&(1+q^{-m})^2\\
   r,s'&q^{-m}&q^{-1}&(1+q^{-m})(1+q^{-1})
 \end{array}                                                        \tag{CBR36}
\]
两者都至多 \(9/4<4\)，并且趋于一。§8.3 用 \(m=d\) 代替首张表的维数，第二个字母的有效 \((g,t)\) 数改成 \(\ell\)，比例照旧。未迹去共同记录时没有此推论，也未把它当作真实 Wilson 的所有分离私臂上界。

## 9　结论边界与复算

* **正向衔接。** CBR15–17、37 把异向点投影不对易转为一条正宽横带能恢复的普通热迹下端。CBR20–22、38 可在有限重根上加大所需维数。CBR25–26、39–41 用同一张普通墙的实际条件概率作必要检验。若能给 CBR14 的新增一个趋零的上端，便能排除两投影不对易。本文未给出这样的 Wilson 上端。
* **核查重点。** 先核换轴所需各正紧盒输入及相同实际切片。条件分离秩对格和给定量一致，极限次序按 CBR4–5。只给一条横带的情形靠带内两道微窗，不能把零宽的线直接当作该带。CBR8 先把取一的向量还原到全空间，CBR13 只在迹上配平。CBR21 不要求绝对值保持单一激发根。
* **反向对照。** §7 排除先压再乘及从正新增反推不对易。§8 排除仅凭指定交叉布局、各自的任一单侧实现和迹去公共记录以后的乘积支配来推出对易。§8 的字母集中在指定位置，未提供任意换位缩窗的一致实现、四维反射开核或跨盒的同一普通迹。所有有限表均为代数或条件秩检验，无 Wilson 抽样。

从项目根运行

```bash
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-crossbar265/check.py --lean
```

去掉 `--lean` 只需 Python 3 与 NumPy。加上该项读取 `VerifiedCore/lean-toolchain` 及已有的 Mathlib 编译缓存，通过 elan 运行 Lean 4.32.0，警告按错误处理。程序离线生成测试表，随机种子在源文件里，不写结果文件。

| 入口 | 本次复算内容 |
| --- | --- |
| `test_compression` | 32 组四结果投影扩张，64 个根块，96 次热加权比较。压缩均有跨根输出且先压再乘失效，192 个逐根下界严格 |
| `test_three_axes` | 62 组三轴例，核对 2,232 个包含三轴的长度四的字 |
| `test_windows` | 19、20 步两种格上 18 组宽度组合，核对单横带、双横带行列分组、72 个嵌套比较和 351 次真平移 |
| `test_lattice` | \(d=2,\ldots,9\) 的 8 组 CBR22，由三条向量逐坐标分出 284 个原子 |
| `test_intersection` | 24 组四维投影，分别闭合再交的下端均为四，先交再闭合均为二 |
| `test_information` | 720 份有条件记录的复张量检验，399 份非空。另按信息链分成 1,800 份首次过线分项 |
| `test_holder` | 不用信息链，按实际展平秩独立检验 CBR39。共 7,000 份，5,136 份非空，另有 15 份趋近等号的对角表 |
| `test_ideal` | CBR41 的六个字母尺寸及三种热长，共 18 组热对角、边缘和高区质量比较 |
| `test_fibres` | 26 张表共 124,112 个互异坐标，62,056 个唯一解纤维、24,316 个等权多解纤维及 2,516 个反向截面。14 张表两种标记不等重 |
| `test_permutations` | 最小模型上 12 只实或复叠加向量的 24 份约化态，各自枚举 \(24^2\) 次独立置换，共 13,824 项 |
| `test_rational` | 7,140 个有理夹角参数、其中 60 次热范数取等，320 组支撑比例和支配常数 |

本次 11,209 次浮点等式比较最大标度误差 \(1.29\times10^{-13}\)，容差 \(2\times10^{-9}\)，秩判别阈值 \(10^{-8}\)。纤维计数及有理恒等式另用整数和分数。数表不充当极限证明。

[Audit.lean](Audit.lean) 的 52 条引理全部通过，逐条读回公理清单，仅允许 `propext`、`Classical.choice`、`Quot.sound`。其中 `liftVector`、`liftIntersection` 处理取一时的还原，`productRange`、`rankTwice` 处理像与半秩，`traceOnFixed`、`jointBound`、`gainBound` 和 `hsRank` 给实有限维的迹和热范数因子。新增 `nestedGap`、`traceOnIntersection` 核对嵌套向量差和交空间的迹下端。`sliceEnvelope`、`marginalCost`、`holderWeights`、`holderNormalized` 核对实有限表的截面 Cauchy、边缘消去、权重和归一化 Hölder 步。`maskedDomination`、`orderTransport`、`traceTailOnIdeal` 核对支配、正映射和余迹。Lean 输入已包括相应代数前提，未形式化 Wilson 的原限、条件秩闭包的几何比较、序格闭包、概率高尾极限或整个反例族。
