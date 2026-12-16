# 有界的半移奇读数与整圆原热浴

沿用 [#108 短圆](../physical-holonomy108/TRACE.md) 的普通转移 \(T\)，在**同一空间**除以普通首根，片底测度为概率 Haar，\(K(t)=\operatorname{Tr}T^t\)。\(g\) 是一条空间轴的半周期平移，\(P_-=(I-g)/2,\ K_-(t)=\operatorname{Tr} P_-T^t\)。先用实际格步时长 \(l=8d\)，\(d\ge1\)。各片上的 \(T^s\) 和下文 \(J\) 都采用积分算子核，未逐点乘幂。

## 1　一个符号已经看见一整根热概率

取一个实归一的 \(g\) 奇 Gauss 本征函数 \(\psi\)，\(T\psi=\nu\psi,\ \nu>0\)。令 \(f=\operatorname{sign}\psi\)，零点取零。则 \(|f|\le1,\ gf=-f\)。记 \(M_f\) 为乘法算子。普通圆上有
\[
 E[f(X_0)f(X_{4d})]={\operatorname{Tr}(T^{4d}M_fT^{4d}M_f)\over K(l)}
          \ \ge\ q:={2\nu^l\over K(l)} .                           \tag{B6}
\]
因为 \(M_f\) 交换正负两种字符，谱和每项非负，两种次序的贡献相等。只留其中的负字符编号 \(\psi\)，两份合计
\(2\nu^{4d}\langle|\psi|,T^{4d}|\psi|\rangle\ge2\nu^l\)。
最后用实际热核逐点非负。这里不要求 \(\psi\) 或其相对于热边缘的幅度有上端。若有其他简并根，仍只收其中一根。取符号以后不再假设函数属于原本征空间。

## 2　把同一读数的方差也压到同阶

令
\[
 J=T^d M_f T^d,\qquad
 F={J(X_{-d},X_d)\over T^{2d}(X_{-d},X_d)},\qquad
 G={J(X_{3d},X_{5d})\over T^{2d}(X_{3d},X_{5d})}.
\]
这是分别给定本臂两端后的条件平均，逐点模不超过一。分母严格正。两闭臂内部不交，先同时给定四端后作条件积分，故 (B6) 保持成 \(E FG\ge q\)。二者都是半移奇，均值为零。它们不需要带内的时间边。

置
\[
 \begin{split}
 \alpha&=K(l)/K(l/2),\qquad
 D^2=K(3l/2)-K(l)^2/K(l/2),\qquad M=2K_-(l/4),\\
 v&=\min\{1,(\alpha M+D\sqrt M)/K(l)\}.
 \end{split}
\]
则
\[
              q\le E F^2=E G^2\le v .                              \tag{B7}
\]
先用换字符和 \(\|M_f\|_{\rm op}\le1\)，得到
\(\|J\|_{\rm HS}^2=\operatorname{Tr}(T^{2d}M_fT^{2d}M_f)\le M\)。
真实两端律给
\[
 K(l)E F^2=\iint T^{6d}(x,y){|J(x,y)|^2\over T^{2d}(x,y)}\,dx\,dy.
\]
把 \(T^{6d}\) 写成 \(\alpha T^{2d}\) 加余项，后者的 Hilbert–Schmidt 范数正是 \(D\)。因 \(|J|\le T^{2d}\)，余项配对至多为 \(D\|J\|_{\rm HS}\)，得 (B7)。这里采用同一个 \(K(l)\)，若擅自把短段改用另一个归一，余项未必有界。

重要的是只需两份奇热权和一个短时热谱差。\(K(l)\) 可以任意大。若直接拿未平滑的 \(f\) 在 [重叠块 (B4)](CHAIN.md) 取 \(v=1\)，\(v/q\) 会随热秩增长，本页的结论会损失一致性。

## 3　接到原实表

在 \(u_j=2^ju_0\) 的空间立方，普通圆时长 \(u_j/2\)，\(la\to u_j/2\)。假设 [#108 的立方费用](../physical-bulk108/CUBE.md) 满足
\[
 \sup_j Q_j<\infty,\quad
 X_j=K_j(1)^2/K_j(2),\quad
 Q_j=X_j[K_j(1)K_j(3)/K_j(2)^2-1],
\]
本节 \(K_j(t)\) 的实际物理时长为 \(t u_j/2\)。同时保留同一上游表的全部前提，尤其保留 [#107 的形状与标记比较](../physical-mark107/README.md) 及 [#108 (S3)–(S4)](../physical-windcheck108/CUBE.md)。以下是它们的应用，未在本页重证上游命题。

若**无严格有限初值**，则在该立方 \(u_j\min E_i\) 对至少一个分量为奇的标记有固定有限上端。立方轴置换保持普通谱，故对任一预定轴都可选到这样的奇根。其热权在同一提取的充分晚原格上有固定正下端，来自真实半移两角色的有序根提取，亦可仅用奇热迹在两时长的上下端夹出最大根。另有
\[
 K_j(t)=e^{-t b_j/2}(h_j+O_t(1)),\qquad 0\le b_j\le C,\quad
 h_j=X_j+O(1),\qquad K_{-,j}(1/4)\le C .                           \tag{B8}
\]
这里 \(b_j=u_j^4P(\infty,u_j,u_j,u_j)\)，只扣同一四轴全无限密度。代入 (B7)，首项 \(h_j\) 完全消去，故 \(D^2=O(1)\)。确切地，若 \(h_j\) 大，则
\((h_j+O(1))^2/(h_j+O(1))=h_j+O(1)\)，而 \(h_j\) 有界处直接用 \(K_j(1/2)\ge1\)。于是有与层无关的正常数
\[
                    c/X_j\le q\le v\le C/X_j .                     \tag{B9}
\]

在每个有限原格上取 [重叠块 (B1)](CHAIN.md) 的正生成元 \(H\)。设 \(b\) 一致有界，\(m=\lfloor l/(8w)\rfloor\) 在固定物理层原限序下趋于无穷。选 \(E\) 的冻结层包括 \(\{-m,m,3m,5m\}\) 号分点。由 (B4)，每个充分大 \(j\) 及其相应充分晚的原格，存在**整圆**上有界、Gauss 不变、半移奇的实函数 \(h\)，满足
\[
 \boxed{\quad |h|\le1,\qquad {c\over X_j}\le E h^2\le {C\over X_j},
                    \qquad m^2\langle h,Hh\rangle\le C E h^2 .\quad} \tag{B10}
\]
更具体地，存在同一 \(\Lambda<\infty\)，使仅来自两片的 \(G\) 已有
\[
      X_j \|\mathbf1_{[0,\Lambda/m^2]}(H)G\|_2^2\ge c .
                                                                    \tag{B11}
\]
\(G\) 保持 (B7) 的幅界和二矩。原单边时 \(m^{-2}=64/l^2\sim256 a^2/u_j^2\)，\(w\) 层窗口时 \(m^{-2}\asymp(wa/u_j)^2\)。可先对每个物理形状、误差和有理缝有限对齐，再按该原周期加细，随后扩原盒，最后令 \(j\) 增大。原格的 \(\psi\) 和条件平均允许随格改变，无需在极限中为函数逐一赋名。

**单侧验收。** 在相同有界费用前提下，若对任一上述块表，在一列 \(j\to\infty\) 上，给定每个固定 \(A<\infty\)，
\[
 \underline{\lim}_{\rm orig}
 X_j\sup_{\substack{|h|\le1,\ h\ {\rm Gauss},\ gh=-h\\
           m^2\langle h,Hh\rangle\le A E h^2}} E h^2
                              \ \longrightarrow\ 0,               \tag{B12}
\]
就有严格初值。亦可用 (B11) 左端对模至多一的两片奇读数取上确界，对每个固定 \(\Lambda\) 检验同样的消失。足够有一组固定的速率、形状和轴。用 [#100 逐相回传](../physical-roofaudit100/BRIDGE.md) 给指定支撑相的共同正隙。\(X_j=O(j+1)\) 来自 (B8) 及 \(h_{j+1}-h_j=O(1)\)，所以在 (B12) 可以用 \(j+1\) 收取更大的乘子。允许有许多局限在稀有外场上的未归一慢根。这里没有证出实际 Wilson 原运行满足 (B12)。

## 4　紧三圆群对照

沿用 [#103 ABEL §1](../physical-ghost103/ABEL.md) 的**另一条** \(U(1)^3\) 三色对角历史，每色 \(B\log(1/a),\ B>8\)，空间为 \(u(4,8,32)\)，普通圆长 \(u\)。取 \(k=(0,0,1)\) 的一份实际主磁面 Fourier 实坐标，沿长轴半移变号。两张对径片各读它的符号。由所列固定有限维总变差输入，相关趋于
\[
                q_{\rm ab}={2\over\pi}\arcsin(\operatorname{sech}(\pi/32))
                            >0.93 .
\]
公式来自二维各向同性标准高斯上两半平面夹角。因 \(\arccos(\operatorname{sech} x)=\arctan(\sinh x)\) 且 \(\sinh(\pi/32)<0.1\)，数值下端成立。在 (B4) 用 \(q=0.93,\ v=1\) 和两个单片，无须假设该历史的普通 \(K(l/2)\) 有界。故允许的每一组块表上，均有幅度不超过一的半移奇读数在固定 \(\Lambda/m^2\) 低窗有至少 \(0.93^2/64\) 的平方投影，\(m\) 充分大。该检验只用变号与传播，未把交换群当成基本 \(SU(2)\) 的原历史，也没有给它附加 (B8)。

## 5　不用有界费用，也可给一个短圆的上端

另取 [#103 单圆判据](../physical-turnaudit103/ONE.md) 的同一空间 \(u_j(4,8,32)\)，普通时间 \(u_j\)，\(g\) 为长轴半移。**这节不假定 \(\sup Q_j<\infty\)**。仍取 (B1) 中 \(b\) 有界、每个固定物理层的 \(m\to\infty\)。在原格 \(l=8d\) 上令 \(\Pi_\Lambda=\mathbf1_{[0,\Lambda/m^2]}(H)\)，并置
\[
 \begin{split}
 U(\Lambda)&=\sup_{|f|\le1,\ f\ {\rm 实、Gauss、单片},\ gf=-f}
                          \|\Pi_\Lambda f(X_0)\|^2,\\
 U_j&=\lim_{\Lambda\to\infty}\underline{\lim}_{\rm orig} U(\Lambda),
 \qquad L_j={K_{-,j}(1/2)\over \sqrt{K_j(1)}} .
 \end{split}
\]
这里 \(K_j(t)\) 用时间 \(tu_j\)，\(L_j\) 也等于同一对径根核 \(P_-A\) 的迹的原极限。速率表暂要求时间平移不变，使 \(X_{4d}\) 同样有上述上端。否则可把 \(U(\Lambda)\) 改成两片各自上确界的最大值。则
\[
          \boxed{\qquad 1-\rho_j\le\sqrt{2 U_j}\,L_j .\qquad}       \tag{B25}
\]
只需奇热迹在两个固定正时长的原极限。全正字符的近零模不收费，负字符也只测单片有界输入。

为证，先对任意 \(F=f(X_0),\ G=f(X_{4d})\) 用 (B3)，取 \(E\) 冻结这两片所在层。沿用 (B4) 前的二项式尾比较，有
\[
 \Re\langle G,F\rangle
       \le \|B^nF\|\,\|B^nG\|+4e^{-m^2/(2n)}\qquad(n\ge1).
\]
记 \(z=\|B^nF\|,\ h=A_0B^nF\)。因 \(B^{2n}\preceq B^n,\ \|h\|\le z\)，(B2) 给
\[
 z^2\le\langle F,B^nF\rangle
    \le \sqrt{U(\Lambda)}\,z+D_n,\quad
 D_n={1\over\sqrt{2n+1}}+
             \sqrt{bm^2\over 2(2n+1)\Lambda}.
\]
故 \(z^2\le U(\Lambda)+2D_n\)，对 \(G\) 相同。这里保留了 \(z\)，若直接用 \(\|h\|\le1\) 会损失一次平方根。

取 (B6) 中最大的奇根 \(\nu_*\)。若奇谱为空，左侧为零。否则由上式，令 \(p_i=\nu_i^l/K(l)\)，有
\[
 2\max_{i\ \mathrm{奇}}p_i
       \le U(\Lambda)+2D_n+4e^{-m^2/(2n)},\qquad
 2\sum_{i\ \mathrm{奇}}p_i\le
       2\sqrt{\max_{i\ \mathrm{奇}}p_i}\ {K_-(l/2)\over\sqrt{K(l)}} .
\]
固定 \(t>0,\ \Lambda>0\)，取 \(n=\lfloor m^2/t\rfloor\)，先按原限序，随后放大 \(\Lambda\)，最后送 \(t\to\infty\)。即得 (B25)。没有对一列原格上的谱投影函数假设收敛。

因而只要最终
\[
                    \sqrt{2U_j}\,L_j\le 15/(14j),
\]
则 \(\prod_{j_0\le i<N}\rho_i\ge c N^{-15/14}\)，由 [#103 (22)–(23)](../physical-turnaudit103/ONE.md) 接到严格初值和指定支撑相的共同正隙。更一般地可在该页 (22) 代入 \(\rho_j\) 的下端 \((1-\sqrt{2U_j}L_j)_+\)。这是充分条件，并未估出实际冷端的 \(L_j\) 或 \(U_j\)。
