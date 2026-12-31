# 在一份已给定的原场上，只改变三路次序

本页证明一个不同于 [TW1–11](TwoWords.md) 的极限。先按 Wilson 原律抽取一份场，并向观察者公开**全部原边**。再独立抛币决定各步次序。我们比较归一中点路径和两条随机路径。结果是各固定表示的条件读数在原场平均一范下收敛，固定热时可以直接算出。给场后路径取值有限，不能在总变差下把条件律换成连续热核。

## 1　整条路径的归一化与读数

沿 [S1–14](Single.md)。四维纯基本表示 \(SU(2)\) 原 Wilson 作用，正面计一次，正键 Haar 概率，\(\operatorname{Re}U\) 是半迹，单位三球度量。\(n=\lfloor\beta^{1/12}\rfloor\)，所有周期至少 \(16(n+2)\)，\(N\) 纵向取偶数。只沿纵轴走**至多一周**。在预定的时位 \(a\in I\) 使用 S1 的三路几何，横距 \(1\le h_a,h'_a\le n^{3/4}\) 按步预置，不同位置的几何可不同。其它步直接共用轴上的原边。记
\[
 \lambda_a=6\det C_a/\beta^2,\quad
        \Lambda=\sum_{a\in I}\lambda_a,\quad
 \lambda_{\max}=\max_a\lambda_a=O(n^{-45/2}),\qquad
 c_i=i(i+2).
\]
无活动时 \(\Lambda=\lambda_{\max}=0\)。两种顺序 \(Y_{a,\pm}\) 及 \(M_a=(Y_{a,+}+Y_{a,-})/2\) 同 S1。令
\[
 W_a=M_a/|M_a|,\quad
 v_a=\tfrac12(Y_{a,+}-Y_{a,-}) W_a^{-1},\qquad L_a=|v_a|^2.
\]
\(M_a=0\) 的零测集合取 \(W_a=X_{2,a}\)，此时 \(A,B\) 为正交纯虚四元数，因而下文纯虚性保持。未活动时令 \(W_a\) 为轴边、\(v_a=0\)。两种顺序的和差正交，故 \(v_a\) 是纯虚四元数且
\(Y_{a,\pm}=(\sqrt{1-L_a}\pm v_a)W_a\)。用 \(W_{<a}\) 和 \(W\) 记各段前缀和全段的有序积。定义
\[
 R_a=\operatorname{Ad} W_{<a},\quad z_a=R_a v_a,\qquad
      G_\sigma W^{-1}=\prod_a^{\rm ord}(\sqrt{1-L_a}+\sigma_a z_a).
                                                                    \tag{VO1}
\]
\(G_\sigma\) 是实际路径，\(W\) 用同一份场构造。\(D_i\) 仍是最高权 \(i\) 的不可约酉表示，\(E_\sigma\) 只对独立公平币积分。对任意固定 \(i\ge1\) 和 \(\Lambda\le T_0<\infty\)，有
\[
 \boxed{\quad
 E_\rho\left\| E_\sigma D_i(G_\sigma W^{-1})
              -e^{-c_i\Lambda/6}I\right\|_{\rm op}
  \le C_{i,T_0}\Big(n^{-1/16}\Lambda+
                    \sqrt{n\lambda_{\max}\Lambda}\Big).
 \quad}                                                            \tag{VO2}
\]
因此两张独立公平号序的相对和乐在每个固定阶的条件平均为 \(e^{-c_i\Lambda/3}I\) 加同阶一范误差。更一般，只要求**两张号序在指定集合 \(D\subset I\) 上取反号，余处相同**，第一张仍在全表逐步独立公平。则
\[
 \boxed{\quad
 E_\rho\left\|E_\sigma D_i(G_\sigma G_{\tau}^{-1})
               -e^{-(2c_i/3)\sum_{a\in D}\lambda_a}I\right\|_{\rm op}
 \le C_{i,T_0}\Big(n^{-1/16}\Lambda+
                    \sqrt{n\lambda_{\max}\Lambda}\Big).
 \quad}                                                            \tag{VO3}
\]
首项刻度与 TW8 的最坏边界可以不同。基本表示下 VO2 的条件均值逐样本恰为 \(\prod_a\sqrt{1-L_a}\,I\)，VO3 则恰为 \(\prod_{a\in D}(1-2 L_a)I\)。这两条读数无须重抽管内原键。

## 2　旋转的局部二阶矩

主要输入是对**任意预定子集 \(B\subset I\)** 的估计，\(\Lambda_B=\sum_{a\in B}\lambda_a\)，
\[
 E_\rho\left\|\sum_{a\in B}
           (z_a z_a^*-\lambda_a I_3/3)\right\|_{\rm HS}
   \le C\left(n^{-1/8}\Lambda_B+
           \sqrt{n\lambda_{\max}\Lambda_B}\right).                 \tag{VO4}
\]
这里 \(^*\) 为转置或复共轭转置。\(R_a\) 读此前的全部中点，不能把它当作与 \(v_a\) 独立的 Haar。给出一个可用于有序乘积的证明。

先证明下列局部条件式。给出步 \(a\) 的 S8 小盒外部 \(\mathcal E_a\)，并保留该盒内每根原边的原 Gibbs 条件律。取系数向量 \(u(U),v(U)\in\mathbb R^3\)，模长至多一。允许它们依赖该盒外的任意记录，要求在盒内每根原键的每个单位左导数有一致常数界（处处成立或弱导数意义，见 [边界审计](Boundary.md)）。则
\[
 E_\rho\left|
 E_\rho\big[\langle u,v_a\rangle\langle v,v_a\rangle
       -\tfrac{\lambda_a}3\langle u,v\rangle\mid\mathcal E_a\big]\right|
           \le C n^{-1/8}\lambda_a .                               \tag{VO5}
\]
证明沿 S10–13 的同一坐标树，令 \(Y_1,Y_2\) 为归一虚向量。先用
\[
    v_a=(\Im A\times\Im B)
               \left(\frac{AB+BA}{|AB+BA|}\right)^{-1}
\]
及 \(AB-BA=2\Im A\times\Im B\)。这里 \(A,B\) 是 S1 的两只闭词。单位化因子距一至多 \(C(|A-1|+|B-1|)\)，由单圈各固定矩界，在二次读数上替换该因子的平均误差至多
\(C\lambda_a\sqrt{(h_a+h'_a)/\beta}\)。剩下 \(h_a h'_a/\beta^2\) 乘 \(Y_1\times Y_2\) 的二次读数。

在 S12–13 的分部里给每个三次以下单项式再乘一个系数 \(u_i v_j\)。无需筛选 S8 的好盒，先在给定 \(\mathcal E_a\) 时写出等式，再对条件误差的绝对值取原平均。S10 的 \(\|u_{\rm 流}\|_1/\sqrt{d_i}\le C\sqrt{d_i}n\) 给出系数求导新费 \(O(\sqrt{d_i}n/\sqrt\beta)\)，乘任一固定次 \(Y\) 的矩仍有此界。为免用整盒最大值 \(W\) 的对数损失，S11、S12 中各边逐项先取固定次范数再求和。由 [Twist S5–6](../physical-tube288/Twist.md) 和同一坐标树，每一根规化边 \(\|V_e-1\|_p\le C_p\sqrt{n/\beta}\)，两条指定闭词改为 \(C_p\sqrt{d_i/\beta}\)，对所有固定 \(p\) 成立。于是 S11 余项的固定次范数至多 \(C_p\|d^*\psi_i\|_1\sqrt{n/d_i}\)。S12、S13 余项也可将 \(W,W^2\) 各换成 \(C_p\)。条件四阶矩递推中总原平均一范误差
\[
 O\big(\sqrt{d_i/n}+\sqrt{d_i}n^2/\sqrt\beta\big)=O(n^{-1/8}).
\]
每次出现系数导数就直接按这个界付，不再微分该导数。保留的高斯矩为
\(E[(Y_1\times Y_2)(Y_1\times Y_2)^*]=2\det(M_0)I_3\)。
乘回尺度，利用 S6 及上面的单位化误差即得 VO5。这里的 \(u,v\) 还可用任一有限个这种系数的乘积或矩阵元代替，误差常数可依固定维数。

**如何处理远前缀和零分母。** 若按给定纵段从头走，用 \(R_a\) 的各行作为系数。先将各个出现在当前盒中的 \(\operatorname{Ad}W_b\) 用光滑收缩延拓，在 \(|M_b|\ge1/2\) 不变，\(|M_b|\le1/4\) 取零，中间系数光滑从零到一。只有距 \(a\) 环面时距至多 \(3n+2\) 的位置可能需要这样做。导数一致有界，因为每根横键最多用于前后两步，纵键只用于一步，一步各路仅用有界次数。其它因子仅需可测收缩。改动概率由 \(E L_b^p\le C_p\lambda_b^p\) 和 \(O(n)\) 次并集得 \(O(n^{-D})\) 对每个固定 \(D\) 成立。该矩界由 S1 两圈的固定次矩、Cauchy 与 S6 直接得到。改动对 VO5 左边的误差由二阶矩吸收。取
\[
       B_a=z_a z_a^*-\lambda_a I_3/3 .
\]
因此 \(E\|E[B_a\mid\mathcal E_a]\|_{\rm HS}\le Cn^{-1/8}\lambda_a\)，且
\(\|B_a\|_{L^2}\le C\lambda_a\)。此处 \(B_a\) 与前文的闭词 \(B\) 不同。

**正交差。** 将一周切成长度至多 \(N/2\) 的两段，分别在各段起点重置标架。旧标架只对一整段施以同一正交共轭，估计矩阵和的范数不变。按步首位置从小到大，在每半周中记 \(\mathcal P_a\) 为从该半周起到步 \(a-4n-3\) 为止读过的全部路径原边。若该下标越过左端则取空。它只读盒外，故
\[
 E\|E[B_a\mid\mathcal P_a]\|_{\rm HS}\le Cn^{-1/8}\lambda_a.
\]
对各步减去这个条件期望。余项按 \(a\bmod(4n+4)\) 分列，同列不同时位正交，跨列用 Cauchy。因此和的二范至多 \(C\sqrt{n\sum_{a\in B}\lambda_a^2}\)。加回可预测部分得 VO4。证法也允许在没有计费的步把 \(W_a\) 换成一条事先指定的 \(Y_{a,\pm}\)，其导数更简单。

## 3　从方向矩到有序乘积

在单位三球标准基 \(e_r\) 上写 \(T_r=dD_i(e_r),\ \sum T_r^2=-c_i I\)。先看一次输出。在第 \(a\) 步对符号求平均得自伴收缩 \(B'_a\)，
\[
      B'_a=I+\tfrac12 T(z_a)^2+O_i(L_a^2),\qquad
      T(z)=\sum_r z_r T_r .
\]
这是沿测地角 \(\arcsin |z_a|\) 的偶 Taylor，在 \(|z_a|>1/2\) 也由有界性成立。若改为反号双输出，用
\(T_r'=T_r\otimes I-I\otimes\bar T_r\)。
虽然三个 \(T'_r\) 不必构成李代数表示，用同一个方向指数的二阶展开仍成立。两者都写
\[
 D_0=\tfrac16\sum_r T_r^2,\qquad
 B'_a-e^{\lambda_a D_0}
     ={\cal L}(B_a)+O_i(L_a^2+\lambda_a^2),
 \quad {\cal L}(Z)=\tfrac12\sum_{r,s} Z_{rs}T_rT_s ,
                                                                    \tag{VO6}
\]
其中双输出时全用 \(T'\)。在单位矩阵向量 \(\mathsf i\) 上，
\((I\otimes\bar T_r)\mathsf i=-(T_r\otimes I)\mathsf i\)，故
\((T_r')^2\mathsf i=4(T_r^2\otimes I)\mathsf i\)，总和给 \(-4c_i\mathsf i\)。

对 VO3 先固定所有不变号的位置所用的公平币结果，在这些步令 \(W_a=Y_{a,\sigma_a}\)，只把 \(D\) 当作活动步。两个乘积的公共末因子精确消去。VO4 的证明对任一这样的固定结果一致。故 VO3 的右侧甚至可只把 \(\Lambda,\lambda_{\max}\) 取到 \(D\) 上，条件也只需 \(\Lambda_D\le T_0\)。下面的证明只在各自的活动集合上求和。

对一只半周，比较左侧随机积和确定积的望远镜展开，余项的原一范至多 \(C_i\sum_a\lambda_a^2\)。首项精确形如
\[
   \sum_a \left(\prod_{j<a} B'_j\right){\cal L}(B_a)
                            \exp\!\left(\sum_{j>a}\lambda_jD_0\right).
\]
右因子确定，左因子为收缩。把其中尚未进入 \(\mathcal P_a\) 的末尾至多 \(4n+4\) 个因子改成恒等，因 \(\|I-B'_j\|\le C_i L_j\)，用 Cauchy 配 \(\|B_a\|\)，所有这种改动的一范至多 \(C_i n\lambda_{\max}\Lambda\)。左因子现可在 \(\mathcal P_a\) 取出。照 VO4 同样分列，得两积差一范至多
\[
             C_i(n^{-1/8}\Lambda+\sqrt{n\lambda_{\max}\Lambda}).   \tag{VO7}
\]
第二半周重置时，比较矩阵 \(D_0\) 在表示的同时共轭下不变。两段的乘积误差直接相加。由此证 VO2、VO3，指数 \(1/16\) 可加强为 \(1/8\)。这一步不靠不同步方向独立，也没有把单次正负号的条件均值相乘来计算反号双输出。

## 4　长段、极短段和通用测试

若计入的 \(\Lambda\to t\in[0,\infty)\)，则在原场概率意义，VO2 给定场的相对位移趋热时间 \(t/6\) 的核，两份独立号序给 \(t/3\)，VO3 给 \(2t/3\)（此处只计 \(D\)）。在 \(t=0\) 时取单位元点质量。先取固定最高权，再以有限表示矩阵元一致逼近连续测试。每个读数有界，所以可改成测试积分的一范。若 \(\Lambda\to\infty\)，均趋 Haar，仍只在弱拓扑。确实先取累计 \(\Lambda\) 达到任意大常数的首段，其超量至多 \(\lambda_{\max}\)。VO6 的 \(D_0\) 在双输出上为
\[
      6D_0=-4c_i I-\sum_r(T_r\otimes I+I\otimes\bar T_r)^2
                     \preceq(-4c_i+c_{2i})I=-4iI .
\]
故首段全算子范数可任意小。后续只乘收缩。对给场后的有限个位置的独立号序还可直接取张量乘积。收敛不保证某个依场旋转的无限高阶试验也有这个结论。

弱时间趋零时，若 \(\Lambda/(n\lambda_{\max})\to\infty\)，VO7 给相对误差意义下各固定阶的实际损失。若只有少数步，仍可在**原平均**中去掉这个附加条件。当 \(\Lambda\to0\) 时直接在全积中只留一次插入，多次误差用
\(\sum_{a<b} E L_a L_b\le C\Lambda^2\)
控制。每步的单独插入用 VO5 及中点延拓，无须分列。于是
\[
  1-\frac1{N_i}E_{\rho,\sigma}\chi_i(G_\sigma G_\tau^{-1})
       =\frac{2c_i}3\Lambda_D\,[1+O_i(n^{-1/8}+\Lambda_D)] .       \tag{VO8}
\]
\(i\ge1\)，\(D\) 可以只含一个时位。纯基本表示的闭词可直接用 S1 复算。不能声称给定场后的单步相对误差趋零。
