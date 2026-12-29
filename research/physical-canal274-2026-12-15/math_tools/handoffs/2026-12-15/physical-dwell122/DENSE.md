# 热容峰区间的等距时间片检验

本节取 [D1–D2](README.md) 的同一个短圆事件 \(B\)。所有根在同一真实格上计算。只需整数步正核，未使用 D4。

## 1　删去每圈 \(k\) 张片的坏事件

令 \(P\) 是只含非平凡三半移特征号的正交投影，具体取任意这些特征号的直和。记 \(w_*\) 为其中的最低能量。已知 \(w_*\le C_0\) 时，取
\[
  t=k\tau\ge1,\qquad \tau/\Delta\in\mathbb N,\qquad
  V=(H K_\tau H)^k,\qquad H=1_{\{XR>q^2/D\}} .
\]
则有
\[
 \boxed{\begin{aligned}
 0\le\operatorname{Tr}P(K_t-V)
        &\le k\operatorname{Tr}P K_t(I-H)
         \le C k\,q^2 D^{-1} e^{-tw_*},\\
 \|P(K_t-V)\|_{\rm HS}^2
        &\le\operatorname{Tr}P(K_{2t}-V^2)
         \le 2C k\,q^2D^{-1}e^{-2tw_*}.
 \end{aligned}}                                                    \tag{D5}
\]
这是对全奇谱的相对控制，最右端常数不依赖于 \(t,k,\tau\) 或裸格步数。在 \(k q^2=o(D)\) 时，迹和 Hilbert–Schmidt 范数相对损失都趋零。特别取 \(q=L^{1/12},\ k=\lfloor L^{13/12}\rfloor\)，在 \(t\asymp L\) 时，间距为 \(O(L^{-1/12})\)，迹损失比例也是 \(O(L^{-1/12})\)。同一事件有效到任意 \(t=o(D)\)，只要选择 \(q\to\infty,\ t\ll k\ll D/q^2\)。选择实长度后可将 \(\tau\) 靠近到整数格步，先固定物理层、\(k\) 和一切要求的余量。

**证明。** 在 \(P\) 的像上工作，\(H\) 与 \(P\) 交换。取 \(A=K_\tau\)，\(C=A^{1/2}HA^{1/2}\)，\(C\le A\)，且 \(C\) 与 \(H A H\) 的正根连同重数相同。在 \(A\) 的本征基上对 \(C^k\) 用谱 Jensen，再对标量 \(x^k\) 用切线，得
\[
 0\le\operatorname{Tr}(A^k-C^k)
   \le k\operatorname{Tr}A^{k-1}(A-C)
   = k\operatorname{Tr}A^k(I-H).
\]
第一项用极小极大。对 \(HAH\) 的单位正根向量 \(v\)，有
\(\langle v,A^k v\rangle\ge\langle v,Av\rangle^k\)，所以
\(\operatorname{Tr}A^k(HAH)^k\ge\operatorname{Tr}(HAH)^{2k}\)。展开差的平方范数即得第二行。不需要 \(A^k-C^k\) 算子非负。以上也可用有限截断和正项极限。

最后由 [S2](../physical-seam121/README.md) 的半移对角式
\[
 \begin{split}
 e^{tw_*}\operatorname{Tr}P K_t(I-H)
 &\le e^{w_*-a_0}\operatorname{Tr}P W_1(I-H)\\
 &\le \tfrac14 e^{w_*-a_0} Z(1) E_{\pi_1}(R1_{B^c})
 \le C q^2/D .
 \end{split}                                                       \tag{D6}
\]
第一行仅把 \(t-1\) 放在同号谱的最低能量上。这里没有指数增长的体积因子。

## 2　短圆和长圆在同一批记录上的判别

令 \(E_k\) 为 \(k\) 张等距片全部进 \(B\)。设 \(U\) 是一根半移，\(P=(I-U)/2\)。在时长 \(t\) 的普通圆与半移闭合圆上，分别使用首根归零的配分 \(K(t)=\operatorname{Tr}K_t,\ K^U(t)=\operatorname{Tr}UK_t\)，以及原归一律 \(\Pr_t,\Pr_t^U\)。在 D5 条件下
\[
 \frac{ K(t)\Pr_t(E_k)-K^U(t)\Pr_t^U(E_k)}
      { K(t)-K^U(t)}
    =\frac{\operatorname{Tr}PV}{\operatorname{Tr}P K_t}
    \in[1-C k q^2/D,1].                                         \tag{D7}
\]
这是普通和扭转两票相减后，相对于同一时长、同一缝的净信号。分母可很小。D7 没有说未加权的两票概率差也占相同比例。一般 \(\pi_t(B)\) 在长圆上可以大。保留 \(k\) 个位置以外的所有真实条件桥，\(E_k\) 与原场上只读这些位置的事件完全相同。

**和公共标签的相容性。** 设短圆上的一组不交标签 \(J\) 在同一个片上可读，且参考律 \(\pi_1\) 下每个保留类概率至少 \(\rho/X\)。例如 [C26](../physical-cross118/README.md) 可先删掉小类。对任意 \(\zeta>0\)，有
\[
 \#\{j:\pi_1(B\mid J=j)>\zeta\}\le C X/(\rho\zeta q^2).
 \tag{D8}
\]
特别是大多数类内 \(B\) 的概率可以很小。**不能由 D8 推出**非平凡热权只落在 \(o(X)\) 个公共类上。将稀有点均匀分散到不同标签仍与 D8 相容。真能推出的是普通圆信号的路径限制 D7，和对所有类联合的误差 D6。

## 3　全部原格层的增长时长

设 \(1\le t\le T\) 且 \(T q/\sqrt D\to0\)。此时可以让 \(\widehat K_t\) 如 D1 检查每一个原格层。D5 的两个相对 \(o(1)\) 仍成立。尤其对任何 \(T=o((\log X)^{2/3})\) 可以选择某个 \(q\to\infty\)。以下证明把每个有限窗的所有奇向量同时保留，不要求根简单。

按递增能量取 \(P\) 内前 \(j\) 个实基向量，令 \(u\) 在其张成空间，\(\|u\|=1\)，其中 \(w_j\le W\)，\(W\) 固定。设
\[
 \epsilon=\tfrac12 e^{(W-a_0)/2}q/\sqrt D,\qquad
 v=\operatorname{sgn}(u)(|u|-\epsilon h)_+.
\]
若 \(P\) 有多种特征号，先逐号作证明再相加。S2 的对角和、点态 Cauchy 及正交归一性给 \(Hv=v\)。同号下这一截断保留特征号。按 S5–S6，
\[
    \|v-u\|_2\le C_Wq/\sqrt D,\qquad
    \sqrt{\mathcal E(v)}\le\sqrt{1-e^{-\Delta w_j}}
                               + C_W(q/\sqrt D)\sqrt\Delta .
 \tag{D9}
\]
要一次截断整个子空间，可考察以下版本。将前 \(j\) 列一起组成行向量 \(u(x)\)，截为
\(v(x)=(1-\epsilon h(x)/\|u(x)\|)_+u(x)\)，零行取零。由 S2 同样支撑在 \(B\)。向量截断对行变量是凸球投影的残差，故为 1-Lipschitz，对截高亦然。仅对行总能量用 D9 型估计会多计 \(j\)。可改用以下正交消元，完全避免该项。

实际上对每个前 \(j\) 维的**单位向量**分别作 D9。压缩核 \(HKH\) 在该号上的前 \(j-1\) 个正根方向上投影 \(v\)。所得映射 \(S^{j-1}\to\mathbb R^{j-1}\) 连续且奇，故有零点。这是 Borsuk–Ulam 定理的一种用法，仅作旁注。设 \(A\) 为前 \(j\) 个原基向量的线性嵌入，\(B'\) 为压缩后前 \(j-1\) 方向的投影。若 \(B'A\) 在行空间的最小奇异值趋零，一般不可直接求逆。为给出只用线性代数的证明，下段从谱测度单列求和，不用这一步。

对原各列 \(\phi_j\) 分别取截断并归一，记作 \(v_j\)。由 S11 有
\[
 \sum_{w_j\le W,\ j\in P}v_j v_j^*
     \preceq(1+C_W q/\sqrt D)P .
\]
固定窗列数有统一上端。由 D9，
\(\langle v_j,Kv_j\rangle\ge e^{-\Delta w_j}-C_W\Delta q/\sqrt D\)。
对幂 \(t/\Delta\) 在 \(e^{-\Delta w_j}\) 处取切线，得到
\[
 \operatorname{Tr}P\widehat K_t
   \ge (1-C_W(1+t)q/\sqrt D)
           \sum_{w_j\le W,\ j\in P} e^{-t w_j}.
 \tag{D10}
\]
上式中只需充分晚的原格。乘 \(e^{tw_*}\) 后的尾由半长迹上端给
\(C e^{-(W-C_0)/2}\)，一致于 \(t\ge1\)，先固定 \(W\) 再放开。平方范数部分用 D5 证明中不带抽片数的中间不等式，再在 \(2t\) 用 D10。全程只须单列求和。

## 4　为什么 D3 的整格版本在峰心会失败

这里给出一族对所有正实时间严格正的半群。与 [H35 的角向对照](../physical-side121/README.md) 相比只改一项角向扩散。它保留单轴的热迹、短时上端和有界第一奇能量，**没有**实现 Wilson 的局部作用、实表换轴或三根独立物理动量。它足以检验从单轴正性和谱费用出发的推断。

取 \(m\) 个固定点 \(B_j\)，每个附一圈 \(S_{j,\theta}\)，另设共用的一圈 \(C_\theta\)，\(\theta\in\mathbb Z/Q\)，\(Q\) 为偶数且至少四。用计数测度，令
\[
 L_0=\log m,\quad D_0=L_0^{4/3},\quad q_0=L_0^{1/12},\quad
 E=A D_0^{3/2}/q_0,\quad
 \omega_k=\frac{Q^2}{2\pi^2}(1-\cos(2\pi k/Q)).
\]
这里 \(A\) 是足够大的固定数。生成元 \(G\) 在三类点的对角为 \(-1,-D_0,-1\)，另在 \(S,C\) 的角频率上分别加 \(-E\omega_k,-\omega_k\)。非对角对称耦合为
\[
        B_j\leftrightarrow S_{j,\theta}:\sqrt{D_0/Q},\qquad
        S_{j,\theta}\leftrightarrow C_\theta:\sqrt{D_0/m}.
\]
取 \(W_t=\exp(tG)\)。加常数单位阵后生成元非负且图连通，所以所有正实时间严格正。平移同时改变全部角度。半移 \(U\) 取 \(Q/2\)，另两根恒等。零角部分和 H35 相同，有 \(m-1\) 个零根，首根
\(r_+=(-(D_0+1)+\sqrt{D_0^2+6D_0+1})/2\to1\)。
每个非零角除 \(m-1\) 个 \(-D_0-E\omega_k\) 外，余下的矩阵为
\[
     G_k=\begin{pmatrix}-D_0-E\omega_k&\sqrt{D_0}\\
                        \sqrt{D_0}&-1-\omega_k\end{pmatrix}.
 \tag{D11}
\]
因 \(E\ge1\)，非零角热和由 H35 原表上控，故 \(Z(t)=m+O_t(1)\)，相同短时上端成立，\(X=Z(1)^2/Z(2)=m+O(1)\)。在固定 \(m\) 还可让 \(Q\to\infty\)。从 \(k=1\) 得有界的第一奇能量，且共同减法的热容峰长与 \(L_0\) 同阶。

现在 \(q=(\log X)^{1/12}\)，事件仍为 D1。固定点全部不在 \(B\)。每个 \(S\) 点上
\[
 W_1(S,S)\ge\frac{1-1/m}{Q(D_0+1)},\quad
 (P W_1)(S,S)\le \frac{C D_0}{m Q E^2}
                         +\frac{C}{Q}e^{-D_0-cE},                \tag{D12}
\]
其中 \(P=(I-U)/2\)。第一式取零角零根。第二式中 \(G_k\) 的较大根的 \(S\) 分量平方至多
\(D_0/[D_0-1+(E-1)\omega_k]^2\)，且其热权至多 \(e^{-\omega_k}\)。较小根及零和部分按 \(-D_0-E\omega_k\) 付费。对奇频率求和用
\(\omega_k\ge c\min(k,Q-k)^2\)。于是
\(XR(S)\le C D_0^2/E^2+o(q_0^2/D_0)\)。
先定足够大的 \(A\)，所有 \(S\) 点均被排除。每个 \(C\) 点上第一奇频率给对角下端 \(c/Q\)，总对角至多 \(C/Q\)，所以 \(B\) 恰为 \(C\) 圈。

固定 \(m,Q,t\) 先令 \(\Delta\to0\)，
\((H e^{\Delta G}H)^{t/\Delta}\) 在留下的空间中趋于 \(\exp(tHGH)\)，由矩阵指数一次展开可得。压缩后最大奇指数为 \(-1-\omega_1\)。压缩前 \(G_1\) 的较大根为
\[
 -1-\omega_1+
 \frac{2D_0}{\sqrt{[D_0-1+(E-1)\omega_1]^2+4D_0}
                      +D_0-1+(E-1)\omega_1}
             \ge-1-\omega_1+c D_0/E.                             \tag{D13}
\]
压缩后奇热迹按 \(\sum_{k\ {\rm odd}}e^{-t(1+\omega_k)}\) 计。对 \(t\ge1\) 该和至多 \(C e^{-t(1+\omega_1)}\)，可用最低频率与其余频率的高斯和，常数可取一致。首指数归零不影响比值。因此
\[
 \boxed{\quad
 \limsup_{\Delta\downarrow0}
  \frac{\operatorname{Tr}P\widehat K_t}{\operatorname{Tr}P K_t}
      \le C\exp(-ct q_0/\sqrt{D_0}) .\quad}                        \tag{D14}
\]
在 \(t\asymp L_0\) 右端趋零。D3 的两个量词不能合并。若改让 \(1\ll q_0\le\sqrt{D_0}\)，D12–D14 也适用，故对这种按普通短圆信号选点的做法，D10 的时长费用有同阶障碍。只保留 \(C\) 圈会丢失大量奇热权，若把 \(S\) 点也加回，整片概率仍小且可以保留全部奇热权。反例没有排除更合适的选集。

## 5　同形状和改变长度的物理区别

D5 适用于三色自由场的任一有相同上游量的正核。紧 \(U(1)\) 和自由 Maxwell 的长轴动量 \(2\pi/x\) 在方盒 \(x=Y\) 给 \(Y E=2\pi\)，在固定 \(Y\) 时随 \(x\to\infty\) 给零。这里改变的是同一空间盒的时间长度，未交换两种纵向极限。固定比例的共形热表可以停留在有界 \(X\)，因此也未对 Banks–Zaks 或热边界 \(\mathcal N=4\) 构成矛盾。单个有限横向热临界 \(Z_c\) 与增长周期上的必要条件是两个不同的极限。这里未推出三维 Ising 临界模型的正隙。实际还需证明同一历史的 S1 或可替代费用，并在固定形状给出排除这些稀有路径的作用估计。
