# 第 136 轮　同一稀有集的全裸步驻留

2026-12-16。承接 [UW1–6](math_tools/handoffs/2026-12-15/physical-surgery134/WINDOW.md)、[VI1–27](math_tools/handoffs/2026-12-15/physical-visible135/README.md)、[T1–32](math_tools/handoffs/2026-12-15/physical-torus135/README.md)。固定四维基本表示 \(SU(2)\) 的原历史、完整 Gauss 热表、同一四体积减法及 [S1](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)。下文有限格估计另列，应用部分再加 **P1b 的反设**。在同历史无严格初值的前提下，存在 \(X_n\to\infty,\ c_n\to0\) 的子列。本页只给此列的必要条件及其反向检验。未从原作用证明这些条件不能成立。

**进展。** 在普通圆上事先给一张单片稀有集 \(H\)，将所有离开 \(H\) 的路径删去，保留原权重。即使在**每一个裸格时刻**检查，保留的奇动量热迹仍占原奇动量热迹的 \(1-o(1)\)。同一集合还留住每个固定正能量窗内的全部方向，包括平移全零的方向。比较谱时直接在受限真一步上取幂，无需假定任意实次幂的核非负。

用同一普通圆的两张对径片，可以定义一个介于零和一的接受概率。给接受后，两半弧沿用实际条件桥。若此坏列存在，以趋一的条件概率，**整条时间路径从不走出 \(H\)**。包括时刻数先随裸格加细发散的情形。与只读三张片的检验相比，接受率可由奇动量热迹精确给出，路径内还可选任意首达时刻。判据读整个空间片，暂未给 \(H\) 的局域低精度替身。

## 1　有限格引理

### 1.1　真实正步和一次支付的参考振幅

在概率 Haar 上，令 \(T\) 为去首能后的真实一步，实自伴，\(0\preceq T\preceq I\)，逐点非负。写 \(a_0\) 为一步的物理时长，\(T_t=T^{t/a_0}\)，只用整格 \(t/a_0\)。正谱方向有 \(T_t\psi_i=e^{-t E_i}\psi_i\)，零核方向能量为无穷。给固定可用的 \(R>0\)，\(K_t=\operatorname{Tr}T_t\)，
\[
 g(x)=\sqrt{T_R(x,x)/K_R},\qquad \mu(dx)=g(x)^2 dx .
\]
原 Wilson 圆有 \(g>0\)。未除首能的同一原圆给同一 \(\mu\)，因为整圆标量抵消。


令 \(u>0\) 为一个可用的物理弧长，\(l=u/a_0\)。不取零时迹。由逐点核非负，对谱坐标组成的向量用积分三角不等式得到
\[
 T_tg\ge\sqrt{T_{R+2t}(x,x)/K_R},\qquad
 \|T_tg-g\|^2\le 2(1-K_{R+2t}/K_R).                             \tag{ST1}
\]
第一式可先用有限列再单调取极限。由对角序根号不超过 \(g\)，故内积至少为迹比。

令 \(N\) 为逐点非负的有界积分核，记 \(b=\|N^*g\|_2\)。不要求自伴或正半定。设
\[
         B=\frac1l\sum_{k=0}^{l-1} T^k N,\qquad
 H=\{BB^*g>\lambda^2g\}\cup\{g=0\},\quad S=1_H,\quad C=1-S .
                                                                    \tag{ST2}
\]
\(S,C\) 均为乘法算子。只要 \(T,N,g\) 有共同片对称性，这张集合即保持该对称性。置
\[
 b_* = b+\|N\|\sqrt{2(1-K_{R+2u}/K_R)} .
\]
由 ST1，\(\|B^*g\|\le b_*\)。从 \(\langle g,BB^*g\rangle\) 和补集上对 \(C BB^* C\) 用权 \(g\) 的 Schur 检验得到
\[
                  \mu(H)\le b_*^2/\lambda^2,\qquad
                  \|C B\|\le\lambda.                            \tag{ST3}
\]
此处平均的是**识别方向的正上包络**。只对 \(g\) 作平均不自动给首次离开估计。若 \(b_*=0\)，可只用 \(\{g=0\}\)。

### 1.2　首次触及求和

从 \(S\) 内出发，检查时刻 \(0,1,\ldots,n\)，碰 \(C\) 即停。记
\[
      A=STS,\qquad
      R_0=C,\qquad R_j=(ST)^j C\quad(j\ge1),\qquad
      F_n=\sum_{j=0}^n R_j .
\]
**注意** \(F_n\) 的范数一般不受一控制。不能把不同时间抵达的权直接用 ST3 收一次。如下把平均移进首次触及的和。对任意非负函数 \(f\)，
\[
 \begin{split}
 F_n B f
 &= \frac1l\sum_{j=0}^n\sum_{k=0}^{l-1}(ST)^j C T^k Nf\\
 &\le \frac1l\sum_{i=0}^{n+l-1} T^i Nf .
 \end{split}                                                      \tag{ST4}
\]
每个 \(i=j+k\) 下，按路径第一个 \(C\) 的时刻拆分，所有项不交。这给有界性，但尚未给小量。为了使 ST3 真正传给 \(F_n\)，须利用从补集继续传播的**最大函数**或相应的势，下一节给出所用版本。

## 2　按命中势选择集合

令 \(0<q<1\)，\(A_q=(1-q)(I-qT)^{-1}\)。用整步正几何和，\(0\preceq A_q\preceq I\)。对 \(u>0\)，可取 \(q=\exp(-a_0/u)\)。任意 \(q\) 均可。设 \(f\ge0\) 且 \(qTf\le f\)，叫作超调和函数。对任意 \(n\) 及上述首次触及核都有
\[
                  \sum_{j=0}^n q^j R_j f\le f.                \tag{ST5}
\]
由 \(f=C f+S f\ge C f+qST f\) 迭代即可。以下以这条逐点不等式处理任意多的格步，不需要在壳内有局部谱隙。

### 2.1　两份超调和函数的比值

对 \(U\ge0\)，令 \(r=A_q U,\ p=A_q g\)。二者均满足 ST5，\(p>0\)。设
\[
 H=\{r>\lambda p\},\qquad
  \sqrt{\mu(H)}\le\|p-g\|_2+\|r\|_2/\lambda .                    \tag{ST6}
\]
在 \(H^c\)，\(r\le\lambda p\)。故在全部输入点都有
\[
       \sum_{j=0}^n R_j r\le q^{-n}\lambda p .                  \tag{ST7}
\]
若 \(T^k f\) 在所有 \(k=0,\ldots,n\) 逐点模均不超过 \(r\)，则所有曾碰 \(H^c\) 的路径对 \(T^nf\) 的总带号贡献满足同一上端。若需要允许按路径取任意子集，应改用 \(T^k|f|\le r\)。注意若 \(\|r\|\) 为常量而 \(f\) 归一，ST6 没有给稀有性。这也是为什么还要取**局域比较的分母**。

### 2.2　一个能同时处理整张表的选择

以下是主引理。丢弃 ST2 的均匀权，真正用
\[
    p=A_q g,\qquad B=A_q N,\qquad
    H=\{BB^*p>\lambda^2p\},\qquad C=1_{H^c},\quad S=1_H.         \tag{ST8}
\]
这里 \(A_q\) 的恒等项保留，\(B\) 含一个正时刻，所以用真积分核。相同证明允许任何逐点非负 \(B\) 且 \(qTB\le B\) 逐点成立。取 \(d_*=\|A_qg-g\|\)。因 \(p>0\)，
\[
 \sqrt{\mu(H)}
 \le d_*+\lambda^{-1}\|B^*p\|
 \le d_*+\lambda^{-1}(\|N^*g\|+2\|N\|d_*).
                                                                    \tag{ST9}
\]
第一步为 \(\lambda^2\int_H p^2\le\langle p,BB^*p\rangle\)，没有将 \(\lambda^{-2}\) 留在平方根外。对称性取与 ST2 相同的约定。

以 \(A_n^H=(STS)^n\) 记检查首末和内部全部格步的受限核，\(A_0^H=S\)，定义
\[
       J_n=T^n-A_n^H=\sum_{j=0}^n R_j T^{n-j}\quad(n\ge0).
\]
它是逐点非负的核，可能有负本征值。令 \(D\) 是任意满足 \(|D|_{\rm pt}\le J_n\) 的核。则
\[
           \boxed{\qquad \|D B\|_{\rm op}\le q^{-n}\lambda .\qquad} \tag{ST10}
\]
所有访问过补集的路径中任选可测子事件或乘模至多一的函数均可。需要**在该段内**检查，若还要读取外段，应使用后文整圈估计。

证明取 \(L_n=J_nB\)，它逐点非负并逐点支配 \(|DB|\)。对任一非负输入 \(f\)，由 \(qTB\le B\) 与 ST5 得
\[
       L_n f\le q^{-n}\sum_{j=0}^n q^j R_j Bf
                       \le q^{-n} B f .
\]
取 \(f=B^*p\)，在首次触及时 \(CBB^*p\le\lambda^2 C p\)，再用 ST5，得到
\[
       L_n B^*p\le q^{-n}\lambda^2 p,\qquad
       L_n L_n^*p\le q^{-n}L_nB^*p\le q^{-2n}\lambda^2 p .
\]
对最后这个正对称核作一次 Schur 检验，得 ST10。这里时间求和的抵消由首次触及互斥和 \(qT B\le B\) 完成。没有逐时估计每个 \(R_j\) 的算子范数，也不用将小例外乘 \(n\)。

### 2.3　把预解放回真实热窗

取 \(q=e^{-a_0/u}\)。ST1 和真实热迹给
\[
 \begin{split}
 d_*^2 &\le 2\sum_{j\ge0}(1-q)q^j(1-K_{R+2ja_0}/K_R)\\
       &\le 2(1+2u/R)\,(1-K_{2R}/K_R).                         \tag{ST11}
 \end{split}
\]
后一步逐能量用 \(1-e^{-2ja_0 E}\le (1+2ja_0/R)(1-e^{-RE})\)，且 \(a_0 q/(1-q)\le u\)。所以只付两只固定时长的真实迹。\(A_q\) 的定义虽含任意长的原路径，控制误差时可以在有限原格先完成几何和，再作上游的固定物理前缀提取。没有在极限的时间表上额外假定连续 Markov 核。

若 \(D_0\) 和 \(T\) 对易且 \(|D_0|_{\rm pt}\le N\)，则 \(|A_qD_0|_{\rm pt}\le B\)。记 \(J\) 为上文任一被 \(J_n\) 支配的核。取模后应用 ST10 得
\[
 \|J A_qD_0\|\le q^{-n}\lambda,\qquad
 \|J P\|\le q^{-n}\lambda/\alpha
 \quad\text{若在 }{\rm ran}\,P\text{ 上 }|A_qD_0|_{\rm sp}\ge\alpha>0 .
                                                                    \tag{ST12}
\]
后一个模指谱模，\(P\) 要取和两者对易的正交投影，\(D_0\) 自伴。特别零时刻取 \(C\) 即给全子空间集中。能量 \(E\) 上有
\[
  1\le A_q(E)^{-1}=1+\frac{q(1-e^{-a_0 E})}{1-q}\le1+u E .       \tag{ST13}
\]
故在固定正时间之后接调用预解的逆，不会付 \(a_0^{-1}\)。这一点必须与 ST10 同时使用。

### 2.4　再付右端可省一次根号

对上文的 \(D\) 另有
\[
       \boxed{\quad\|B^*D B\|\le q^{-n}\lambda^2.\quad}          \tag{ST14}
\]
用 \(B^*p\) 给逐点非负对称核 \(B^*J_n B\) 作 Schur 检验即可。若此权在某些点为零，则对应 \(B\) 的列为零，删去不影响。一般 \(D\) 不对称，可先按点态模比较。如 ST12，夹在两端的 \(B\) 都可以换成 \(A_qD_0\) 而保留左端伴随号。于是对 ST12 的谱投影有
\[
              \|P D P\|\le q^{-n}\lambda^2/\alpha^2 .            \tag{ST15}
\]
单端和双端估计的适用范围不同。

### 2.5　普通路径曾经进入也罕见

将 \(H\) 和补集交换，令 \(J_n'\) 为曾经碰到 \(H\) 的核。现在用 \(w=BB^*p\)，它满足 \(qTw\le w\)，且在 \(H\) 有 \(p\le w/\lambda^2\)。由与 ST5、ST10 相同的首达分解，
\[
 0\le J_n'p\le q^{-n}\min(p,w/\lambda^2),\qquad
 \langle p,J_n'p\rangle\le q^{-n}\|B^*p\|^2/\lambda^2,\qquad
 \|J_n' p\|^2\le q^{-n}\langle p,J_n'p\rangle .                 \tag{ST16}
\]
两份最小值的第一份也可由 \(J_n'\le T^n\) 逐点得到。特别当 \(\tilde g\) 是另一归一非负振幅时，
\[
     \langle\tilde g,J_n'\tilde g\rangle
       \le q^{-n}(\|B^*p\|/\lambda+\|\tilde g-p\|)^2 .           \tag{ST17}
\]
逐点比较给 \(\|J_n'\|\le1\)，展开左右差即可。若只用 \(\|J_n'p\|\le1\)，会把端点误差错误地留在线性阶。

取 \(R=2s,\ n=s/a_0\)，\(\rho\) 为普通 \(R\) 圆。两半弧中任一条曾触及 \(H\) 的概率为 \({\rm Tr}(J_n'T_s)/K_R\)。这里两核的积分就是在同一真实半弧上约束事件，另半弧完整。正谱对角上端
\(T_s(x,y)\le K_s g_s(x)g_s(y)\)，\(g_s^2=T_s(x,x)/K_s\)，给出
\[
 \boxed{\quad \rho\{\exists j:X_j\in H\}
 \le \frac{2K_s}{K_R}q^{-n}
       \big(\|B^*p\|/\lambda+d_*+\sqrt{2(1-K_R/K_s)}\big)^2 .\quad} \tag{ST18}
\]
最后一步用 \(K_Rg^2\le K_sg_s^2\) 的对角序。两条弧的端点允许重计。这里检查全部 \(2n\) 张裸片，右侧只有两条真实弧的费用。

## 3　半移奇谱和全零行同时留在一只真圆

### 3.1　基本假设与同史代入

下文始终固定 [S133.4](math_tools/handoffs/2026-12-15/physical-spectral133/README.md) 的内部层 \(m\)，保留联合平移、整重数、同一四体积减法和 [原指定相接口](math_tools/handoffs/2026-12-14/physical-roofaudit100/BRIDGE.md)。使用 [VI2–4](math_tools/handoffs/2026-12-15/physical-visible135/README.md) 的固定空间或移动长盒 \((L,Y,Z)\)。后者 \(Y,Z>0\) 固定，\(L\to\infty,\ L\sqrt{\epsilon_n}\to0\)，\(\epsilon_n=c_n+1/X_n\) 是进入该长层段的参数，与本文的步数 \(n\) 分开。沿每一有限物理前缀，先定所有形状、读数精度、整除、固定时间和保留的平移角色，依次加细和扩外盒，之后才送层和长度。用 \(s/a_0\) 是 32 倍数的格，实参在同一提取的真实整步上逼近。记 \(a\) 为共同减法的最高指数，\(h\) 为热秩主项；固定空间 \(\kappa=1\)，移动长盒 \(\kappa=L^2\)。对一切需要的固定正时长 \(t\) 有
\[
 \epsilon=a+\kappa/h\to0,\qquad K_t/h=1+O_t(\epsilon),
 \qquad M_t={\rm Tr}(P_-T_t)\asymp_t\kappa,\qquad
 P_-=(1-U)/2 .                                                   \tag{ST19}
\]
\(U\) 是第一空间轴实际半平移。若只查有限原格，以下各误差可直接用
\[
   \epsilon_* = 1-K_{4R}/K_{s/16}+M_{s/16}/K_{s/16}
\]
代替 \(\epsilon\)，要求 \(\epsilon_*\le 1/2\)，并保留比较时长间奇动量热迹之比。由 ST19，\(\epsilon_*=O(\epsilon)\)。没有用最高指数的下端。原迹可能很大，所有端点概率仍按本圆归一。

取 \(v=s/8,\ w=R,\ u=R\)，
\[
 D_t=P_-T_t,\quad N=|D_v|_{\rm pt}+|T_v-T_w|_{\rm pt}.
\]
\(N\) 在点规、各空间平移、中心对称下不变，均指两端同步变换。逐点模支配给 \(\|N\|\le3\)，由 VI5 和 UW1–2，
\[
                    \|Ng\|\lesssim\sqrt{\epsilon_*}.             \tag{ST20}
\]
固定 \(0<\lambda<1\)，按 ST8 取同一张 \(H\)，以后允许 \(\lambda\) 随层改变。由 ST11、ST18，
\[
           \rho\{\exists j:X_j\in H\}\lesssim\epsilon_*/\lambda^2.
                                                                    \tag{ST21}
\]
此集合不指定任何一个本征态。

### 3.2　双端压缩，保留谱及重数

在固定能量窗 \([0,E_*]\) 的奇态和固定 \([E_1,E_2]\subset(0,\infty)\) 的全部方向中取任一项，分别以 \(D_0=D_v\) 或 \(D_0=T_v-T_w\) 代入 ST12。由 ST13，对应的 \(\alpha\) 可取
\[
 \frac{e^{-vE_*}}{1+u E_*},\qquad
 \frac{e^{-vE_2}(1-e^{-(w-v)E_1})}{1+u E_2}.                    \tag{ST22}
\]
若需把两者相加，按奇偶正交拆成两块，单端代价最多加倍，双端对每一对分量都可用 ST14。特别地任意 \(k a_0\le R\) 时，固定窗投影 \(P\) 有
\[
 \|J_k P\|=O(\lambda),\qquad\|P J_k P\|=O(\lambda^2).            \tag{ST23}
\]
若在某空间角色上取全部能量不超过 \(E_*\) 的方向且 ST22 有共同正下端，例如半移奇角色，则 \(STS\) 在此角色内第 \(j\) 个按降序的受限本征值 \(\theta_j\) 满足
\[
  e^{-RE_j}-C_*\lambda^2\le\theta_j^{2n}\le e^{-RE_j}
   \quad(E_j\le E_*),\qquad n=s/a_0.                            \tag{ST24}
\]
上端是一步压缩的极小极大，不是逐点全路径比较的算子序。下端在原低窗前 \(j\) 维上用 ST23 与极小极大。于是按 \(-a_0^{-1}\log\theta_j\) 读数的能量误差也为 \(O_{R,E_*}(\lambda^2)\)，包括重根。若只保留离零窗，不能擅自沿用相同的排序号。由 ST23 的单端式，任一固定离零内窗扩大固定余量后，受限窗的维数至少等于原内窗维数。具体可把 \(T_R\) 的内窗投影记为 \(P\)，将 \(A_{2n}^H\) 在扩大窗下方的投影记为 \(Q_-\)。两谱间距 \(\delta>0\)。写 \(X=Q_-P\)，由
\[
 X(T_R|_P)-(A_{2n}^H|_{Q_-})X=Q_-J_{2n}P
\]
得 \(\|X\|\le\|J_{2n}P\|/\delta\)，因为两边分别乘 \(e^{t A_{2n}^H|_{Q_-}}\) 和 \(e^{-t T_R|_P}\) 后从零积至无穷即可。上方同理。因此原窗投到扩大窗近等距。限制至同一有限平移群的任一角色也成立。真实有限前缀可先分离所有要计的整数，若只固定了一个有限商群，就只称相应余类，不能认定整类全是零动量。取 [T5](math_tools/handoffs/2026-12-15/physical-torus135/README.md) 内有质量的全零离零窗时，同一集合也保住其中至少线性于 \(L\) 的重数。

**整张奇表。** 由 ST14 对 \(D_0=D_v\) 的应用，
\[
 \begin{split}
 0\le M_R-\operatorname{Tr}P_-A_{2n}^H
 &=2\operatorname{Tr}(D_s J_n)-\operatorname{Tr}(P_-J_n^2)\\
 &\le 2q^{-n}\lambda^2\!
      \sum_{i\ {\rm 奇}}(1+uE_i)^2 e^{-(s-2v)E_i}
 \lesssim \lambda^2 M_{s/2}. 
 \end{split}                                                       \tag{ST25}
\]
左端非负用 ST24 的压缩上端，适用全部能量。迹恒等式按两半弧展开；第二项是平方可删，第一项在两端夹 \(A_qD_v\)，再用 ST13。ST19 下右侧为 \(O(\lambda^2)M_R\)。这仍是带号的迹比较，没有直接宣称给定某种实际正事件的条件概率。

## 4　两端发一个接受位，整圈核验

### 4.1　原测度下的正概率

只用一只 \(R=2s\) 圆。记 \(x=X_0,\ y=X_n\)，原对径联合密度为
\(T_s(x,y)^2/K_R\)，相对两份 Haar。记
\[
 r(x,y)=\frac{T_s(x,Uy)}{T_s(x,y)},\qquad
 \sigma=(1-r)_+^2,\qquad
 m=E_\rho\sigma=\frac{2M_R}{K_R}\asymp\kappa/h,\qquad
 d\tau=\sigma\,d\rho/m .                                         \tag{ST26}
\]
\(r\) 为两份**边缘**密度比的平方根，给样本后用独立均匀数以概率 \(\sigma\) 留下原场，不交换实际时间键。因为 \(y\mapsto Uy\) 保 Haar，使 \(T_s(x,y)-T_s(x,Uy)=2D_s(x,y)\) 变号，正部平方的积分恰为总平方的一半。真实 \(K_R\) 在比值中消去。给 \(x,y\) 后两弧的内部含时间键，仍是独立的真实条件桥。没有往受限集合内做额外重生。

给定一端对，第一半弧曾出 \(H\) 的条件概率是 \(J_n(x,y)/T_s(x,y)\)。于是
\[
 \begin{split}
 K_R E_\rho[\sigma;\exists j:X_j\notin H]
   &\le 2\iint J_n\,\frac{(2D_s)_+^2}{T_s}
       \le4\iint J_n\,|D_s|_{\rm pt}\\
   &=4\,{\rm Tr}(\widetilde J D_s)
       \le 4 q^{-n}\lambda^2
             \sum_{i\ {\rm 奇}}(1+u E_i)^2 e^{-(s-2v)E_i}.
 \end{split}                                                       \tag{ST27}
\]
首式的二来自两弧，第二式用 \(0\le(2D_s)_+\le T_s\)。关键取
\(\widetilde J(x,y)=J_n(x,y)\operatorname{sgn}D_s(x,y)\)，ST14 允许这个逐点符号。在压缩的双端用 \(A_qD_v\) 后才作迹估计。不能用 ST25 的迹差直接上控任一给定路径事件。

记 \(b(x)=BB^*p(x)/p(x)\)，下式给同一份普通圆校准、同一张名单的全格步双向控制。常数只付固定时长间的迹比。在 ST19 下，
\[
 \boxed{\qquad
 \rho\{\max_{0\le j<2n} b(X_j)>t\}\le C\epsilon_*/t,\qquad
 \tau\{\min_{0\le j<2n} b(X_j)\le t\}\le C t,\qquad 0<t\le1 .
 \qquad}                                                         \tag{ST28}
\]
取 \(t=\lambda^2\)，分别用 ST21 与 ST27。两式可对同一原片的任何**事后所选时刻**使用，包括依赖整个轨迹、甚至用额外随机数选出的时刻。没有把该时刻给到桥分母中。特别 \(t=\sqrt{\epsilon_*}\) 时，两种失败率都是 \(O(\sqrt{\epsilon_*})\)。取 \(t\) 小而固定则普通质量仅 \(O(\epsilon_*)\)，给接受后的整圈驻留率可以任意逼近一。

给 \(\rho\) 的最大值和 \(\tau\) 的最小值取任意耦合，前者不小于后者的概率上端是 \(O(\sqrt{\epsilon_*})\)。在独立时，按 \(2^{-j}\) 分层则有
\[
 (\rho\otimes\tau)\{\max b(X_j)\ge\min b(X'_j)\}
                 =O(\epsilon_*\log(2/\epsilon_*)).
                                                                    \tag{ST29}
\]
用 ST28 在 \(\epsilon_*\) 和一以外各付一次，中间共 \(O(\log(2/\epsilon_*))\) 层，每层由独立性付 \(O(\epsilon_*)\)。端点原子可在普通尾界中把 \(t\) 减半。两份独立原场也可直接按第二份的 \(\sigma\) 加权，未经归一的上端再乘 \(m\)。

### 4.2　不需先找 \(H\) 的判据

对两个整圈律分别采用任意取时规则 \(I,I'\)，不要求相同。记所取空间片的两份律为 \(\rho_I,\tau_{I'}\)。按 \(b\) 的同一分区用 Cauchy，
\[
 \sup_{I,I'} {\rm Aff}(\rho_I,\tau_{I'})
       \le C\sqrt{\epsilon_*}\log(2/\epsilon_*).                 \tag{ST30}
\]
确实最小区间 \([0,\epsilon_*]\) 在 \(\tau\) 下至多 \(C\epsilon_*\)，最大区间 \((1,\infty)\) 在 \(\rho\) 下同阶，其余按 \(b\in(t/2,t]\) 分区，每项至少有一份小量，乘积至多 \(C\epsilon_*\)。因 \(b\) 保平移、点规及整个中心，此式也适用于先在真原片上保留这些对称的完整商类。不能再按数据加工将任意有损报告的亲和度上端沿用。单个指定时刻可比较 [VI25](math_tools/handoffs/2026-12-15/physical-visible135/README.md) 的另一读法。

尤其，若在上述同一物理前缀和同一普通圆上能找两种取时规则（容许依赖场），使得两份所取商片的亲和度沿每条候选坏列在子列上留有正下端，即足以排除该分支。也可只检验普通两次样本，不直接用 \(b\)。令 \(\mathcal D,\mathcal D'\) 是两份整场的耦合，边缘各是 \(\rho,\tau\)，容许按全场选择时刻。则
\[
 \Pr\{\text{两条路径有一对片在上述完整商中相同}\}
                \le C\sqrt{\epsilon_*}.                          \tag{ST31}
\]
在 \(t=\sqrt{\epsilon_*}\) 处用 ST28 的并集。这里允许任一份路径在时间方向反转。反查时刻可不同，无需在另一份也读取同号或同端。对连续群独立样本的恰等概率往往为零，要用此判据，必须提供相容耦合。

**任意一次实际达成的转移。** 若在 \(\rho\) 下给定对径对以后，另一半弧内可以不改变两端而用任意方案制造一次考察到 \(H^c\) 的尝试，且输出的弧是真桥条件律，则 ST27 照用。若输出概率与真条件桥联合的平均相对熵（以 \(\tau\) 的端点作底，方向为输出对真桥）为 \(B_0\)，则
\[
   p_{\rm exit}\log(1/(C t))\le B_0+\log 2                        \tag{ST32}
\]
在 \(C t<1\) 时成立。按二元数据加工即可。这个 KL 必须保留同一 \(R\) 圆的条件分母。路径若等于原场则费用为零，但不能据此声称有离开概率。这个条件把原估计改为一次可能带少量偏差的局部换接，而不要求对每张罕见片给出统一混合速度。

## 5　两端可以各自忘记整个平移框和中心框

### 5.1　把所有非零动量一起计入

在原有限格上取三向全部空间格平移群 \(G_0\)，也可取任意含第一轴半移的子群。记 \(Z\) 为三个空间中心变换所成的群，在 Gauss 上 \(|Z|\le8\)。对 \(y\) 作用时正反约定不影响下文。记
\[
 \Pi=\frac1{|G_0|}\sum_{a\in G_0}U_a,\quad
 P=I-\Pi,\quad D_t^*=P T_t,\quad M^*_t=\operatorname{Tr}(P T_t).
\]
本节 \(D_t^*,M_t^*\) 上星指扩展到全部非平凡角色，\(D_t^*\) 本身是实自伴正半定算子。有限原格等式只用正整步和群作用。
\[
 M_t\le M_t^*=O_t(\kappa),\qquad
 \epsilon_\circ=1-K_{4R}/K_{s/16}+M^*_{s/16}/K_{s/16}=O(\epsilon).
                                                                  \tag{ST33}
\]
这里上端在 ST19 的**同史应用**另用 [DL7](math_tools/handoffs/2026-12-15/physical-dilation134/README.md)。全群上端传回实际格步还用了 [#87 ALIAS](math_tools/handoffs/2026-12-13/physical-shift87/ALIAS.md) 及 [READOUT §3](math_tools/handoffs/2026-12-13/physical-shift87/READOUT.md)。确切地，先定每一层的物理盒、各轴偶格数、能窗边界离谱、半时迹及截尾精度。固定盒的低能主整数代表有界，联合重数保留，窗上方由更短时间的迹压尾。故可以逐固定盒将整个有限群的非平凡权送到三整数非全零的权。每层均可取任意小的绝对误差。之后才在实表上令 \(L\) 增长。只按固定有理缝辨出的极限角色本身不能排除裸格高频混叠。

将 ST20 的 \(N\) 扩大为
\[
        N=|D_v|_{\rm pt}+|D_v^*|_{\rm pt}+|T_v-T_w|_{\rm pt}.
\]
仍有 \(\|N\|\le5,\ \|Ng\|\lesssim\sqrt{\epsilon_\circ}\)。确实
\[
 \||D_v^*|_{\rm pt}g_v\|^2
 \le4\{1-[(K_{2v}-M^*_{2v})/K_v]^2\}
\]
由 UW1 的共同逐点上端方法，比较 \(T_v,\Pi T_v\)，其中后者是非负收缩且核不超过 \(K_v g_v\otimes g_v\)。不随 \(|G_0|\) 付钱。用此 \(N\) 重作 ST8，§§2–4 继续成立，ST19–31 误差改用 \(\epsilon_\circ\)。奇子空间上的 ST22–25 也成立于整个 \(P\) 部分。

### 5.2　去框后仍可接受

上划线记对 \(Z\times G_0\) 均匀平均，作用在第二个变量上。给 \(X_0=x,X_n=y\) 用
\[
     \boxed{\quad
     \sigma_\circ(x,y)=
     \frac{\overline{D_s^*(x,\cdot)^2}(y)}
          {\overline{T_s(x,\cdot)^2}(y)},\quad
     E_\rho\sigma_\circ=M_R^*/K_R,\qquad
     d\tau_\circ=\frac{K_R\sigma_\circ}{M_R^*}d\rho .\quad}       \tag{ST34}
\]
此处全是逐点平方。分子恰是给中心号后，沿平移的方差，再对中心号平均。故分数在 \([0,1]\) 内，两端可**分别**取点规、中心和平移的商。均值由保 Haar 换元和 \(\operatorname{Tr}(D_s^*)^2=M_R^*\)。实际对径裸密度知道至一共同标量即够校准。若只知两端去框的联合律，分母可读，分子仍涉及丢弃相对位置前的开根和。要分开校准和执行。

需要验证给这个分数接受后，仍然保住真实路径的每步驻留。不能把 ST27 的被积式按群先平均后再任意换序。令
\[
       h_t(x)=\sqrt{D_t^*(x,x)},\qquad \|h_t\|^2=M_t^* .
\]
这是受限谱密度的根，在各群作用下不变。对所有相对框，
\(
 |D_s^*(x,ay)|\le h_s(x)h_s(y)
\)
由正半定性。令 \(m_0=\Pi T_s(x,y)\)，则
\(m_0\le\sqrt{|Z|\overline{T_s^2}}\)，因为平均包含当前中心号。由 \(T_s=m_0+D_s^*\) 得
\[
       \sigma_\circ T_s\le (1+\sqrt{|Z|}) h_s\otimes h_s .       \tag{ST35}
\]
这一步没有取 \(\sqrt{|G_0|}\)。

对 \(0\le j a_0\le v\)，在非零动量谱坐标的向量上用积分三角不等式两次，得到
\[
 h_s\le T^j |D_v^*|_{\rm pt} h_{s-2v-2j a_0}
     \le T^j N h_{s-4v}.
\]
具体地，输入向量的第 \(i\) 项为 \(e^{-(s/2-v-j a_0)E_i}\psi_i\)，经带号的 \(T^j D_v^*\) 恰得目标。按几何权加总到 \(v/a_0\)，置 \(c_v=1-q^{1+v/a_0}\ge1-e^{-v/u}\)，有
\[
               h_s\le B h_{s-4v}/c_v .                           \tag{ST36}
\]
因此逐点非负 \(J_n\) 给
\[
 \begin{split}
 K_R E_\rho[\sigma_\circ;\ \exists j:X_j\notin H]
        &\le 2(1+\sqrt{|Z|})\langle h_s,J_n h_s\rangle\\
        &\le 2(1+\sqrt{|Z|})q^{-n}\lambda^2 M^*_{s-4v}/c_v^2.
 \end{split}                                                       \tag{ST37}
\]
末行用 ST14，\(s-4v=s/2\)。ST33 和 ST19 保证 \(M^*_{s/2}/M^*_R=O(1)\)。故 ST28–32 对 \(\tau_\circ\) 成立。这里允许第一轴各次平移和所有横向平移的群阶在原格上发散，费用只随固定的中心群阶改变。

还可在分子仅保留平移 Fourier 表上任意**事前**指定且关于换号封闭的一簇非平凡角色。分数介于零与 \(\sigma_\circ\) 之间，均值是相应热权除 \(K_R\)，ST37 不变。只要该簇热权仍是 \(\gtrsim\kappa\)，条件失败率仍为 \(O(\lambda^2)\)。若仅测单个纵向整数，均值可能小一个 \(L\) 因子，不能径用整簇的相对误差。

### 5.3　一份动量的费用可以只由它自己承担

现在保留两端的相对位置。取 \(G_0\) 的任一非平凡复角色 \(\chi\)，\(P_\chi\) 为相应投影，\(M_{\chi,t}=\operatorname{Tr}P_\chi T_t\)。记 \(a\) 为相对平移，\(z\) 为相对中心变换，令
\[
 \begin{split}
 T(a,z)&=T_s(x,azy),\quad m_z=E_a T(a,z),\\
 A_z&=|E_a\overline{\chi(a)}T(a,z)|,\qquad
 B_z=E_a[T(a,z)\mathbf1_{\{T(a,z)\ge m_z/2\}}].
 \end{split}
\]
预先规定平移方向使 Fourier 系数为 \(P_\chi T_s(x,zy)\) 或其共轭。令
\[
 \sigma_\chi(a,z)=
     \frac{A_z^2}{4 B_z T(a,z)}
        \mathbf1_{\{T(a,z)\ge m_z/2\}} .                         \tag{ST38}
\]
零分母置零。在实际对径片处取 \(a,z\) 都为恒等。\(0\le A_z\le m_z\) 用到了逐点正性，\(B_z\ge m_z/2\)，故 \(0\le\sigma_\chi\le1\)，而
\[
 E_a[T(a,z)^2\sigma_\chi(a,z)]=A_z^2/4,\qquad
 \sigma_\chi(a,z)T(a,z)\le A_z/2 .
\]
沿相对平移积分得 \(E_\rho\sigma_\chi=M_{\chi,R}/(4K_R)\)。即使 \(\chi\) 非实也只计一个角色的迹，未将共轭份数多算。用 \(u_{\chi,t}(x)=\sqrt{(P_\chi T_t)(x,x)}\) 得 \(A_z\le u_{\chi,s}(x)u_{\chi,s}(y)\)。ST36 仍成立，把 \(h_s,h_{s-4v}\) 换为 \(u_{\chi,s},u_{\chi,s-4v}\) 即可。因为输入向量只取该角色的谱列，而在这些列上 \(D_v^*\) 正好作用为 \(T_v\)。因此
\[
 \boxed{\quad
 \Pr_{\sigma_\chi}\{\exists j:X_j\notin H\}
   \le 4q^{-n}c_v^{-2}\lambda^2
                 \frac{M_{\chi,s/2}}{M_{\chi,R}} .\quad}         \tag{ST39}
\]
其中 \(\Pr_{\sigma_\chi}\) 是给接受的条件律，要求 \(M_{\chi,R}>0\)。**所有角色共用一张 \(H\)**。还未证明对相对位置再作遗忘后，每一份小热权仍有 ST39。

例取 DL1 的 \(L\) 及任意定长的纵动量区间 \(|2\pi M/L|\le P_0\)，旁观整数全零，\(M\ne0\)。由 DL2 的正展开，\(\Omega_{0,M}\ge\pi_0\ne0\)，而 DL3 前的有符号展开用 \(|c_d(M)|\le d\) 给 \(f_{\Omega_{0,M}}\) 在动量紧集、正时长紧集上的共同上端。故
\[
         M_{\chi,R}\asymp M_{\chi,s/2}\asymp L,\qquad
             E_\rho\sigma_\chi\asymp L/h .                       \tag{ST40}
\]
先按 ST33 的有限物理前缀联合读出这一批整数。每个角色均有 ST28–32 的同阶界，包含最小非零纵标记的 \(M=1\) 和 \(M\asymp L\) 的固定物理频率。没有把比值 \(M^*_{s/2}/M_{\chi,R}\) 的 \(O(L)\) 额外代价转嫁给普通稀有集。

### 5.4　给一份动量去框时的两个版本

**只读两张对径片。** 用
\[
   \bar\sigma_\chi=\frac{E_z A_z^2}{\overline{T_s^2}},
   \qquad E_\rho\bar\sigma_\chi=\frac{M_{\chi,R}}{K_R}.
\]
分数为 ST34 分子在 \(\chi\) 上的 Plancherel 一项，非实角色可只用其中一个。这是 \(4\sigma_\chi\) 对两张无框片的条件期望，并不意味着整圈的驻留概率不变。由 ST37、ST40，对 \(0<t<1\)，普通轨迹任何时刻 \(b>t\) 和按此分数筛选后任何时刻 \(b\le t\) 的概率分别至多
\[
                C\epsilon_\circ/t,\qquad C L t .                \tag{ST41}
\]
若 \(L^2\sqrt{\epsilon_n}\to0\)，取 \(t=\sqrt{\epsilon_\circ/L}\) 即可。确实在 S133.4 本层没有再移层，压强单调给 \(a\lesssim L\sqrt{\epsilon_n}\)，且 \(1/h=O(\epsilon_n)\)。故 \(L\epsilon_\circ=O(L^2\sqrt{\epsilon_n}+L^3\epsilon_n)\to0\)。这已覆盖 T2。对 DL1 的整个长度范围，尚未把 ST41 的 \(L\) 一般除去。

**允许读各片的无框类。** 设 \(\mathcal C\) 由一周所有单片各自独立取商后生成，则
\[
     \sigma_{\chi,\mathcal C}=E_\rho[\sigma_\chi\mid\mathcal C]
                                                                  \tag{ST42}
\]
在 ST39 对应的路径事例上保留原来的每一项，因这些事例属于 \(\mathcal C\)。分母由普通圆给，概率在零一之间。更直接的读法是取任意代表 \(x_j\)，设 \(\mathcal G=G_0\times Z\)，令 \(a_j\in\mathcal G\)。对全部 \(a_j\) 求和，以
\[
       \prod_{j=0}^{2n-1}T(a_j x_j,a_{j+1}x_{j+1}),\qquad a_{2n}=a_{\rm start}
\]
为权，其中 \(a_{\rm start}\) 指第零张的群元。取 \(\sigma_\chi(a_{\rm start} x_0,a_n x_n)\) 的加权均值即得。由 Haar 对每一片的保持性，按这些有限群分别平均原密度，再取商的条件比，稳定子有重数也相消。点规已经由转移投影，真时间键已积分。相对群元满足一条环约束，故可用开链卷积再合两臂。不要将不同格步的相对群元当成独立。这个公式处理全部 DL1，但需要所有时刻的无框报告。

### 5.5　第三种读法只看两片，允许在分数上调整热时

以下记录一项更通用的估计。任取 \(P'\) 是全体非平凡平移角色内的正交投影，与时间、平移及中心交换，记 \(m'_t=\operatorname{Tr}P'T_t\)、\(h'_t=\sqrt{(P'T_t)(x,x)}\)。定义
\[
       \sigma'(x,y)=\frac{|(P'T_s)(x,y)|^2}
                       {T_s(x,y)^2+|(P'T_s)(x,y)|^2}.
\]
对定点规及同时平移此分数不变。它无需谱根重数的统一上端，就有
\[
      K_R E_\rho[\sigma';\exists j:X_j\notin H]
                  \le q^{-n}\lambda^2 m'_{s/2}/c_v^2 .          \tag{ST43}
\]
因为 \(T_s\sigma'\le |P'T_s|_{\rm pt}/2\)，可用 ST36。分子和分母中 \(P'T_s\) 可同时改用正时核 \(P'T_{s'}\)，其中 \(s'>4v\)，上式 \(m'_{s/2}\) 改为 \(m'_{s'-4v}\)，原场的时长不动。这个分数**不保证**平均有 \(m'_R/K_R\) 阶，ST38 通过正 Fourier 取样专门解决了整份角色的平均下端。

## 6　反查、可增长的长盒和物理边界

### 6.1　全实正半群也能一直留在一小块

给 \(d\) 个状态，平移半步只交换前两个状态。 \(P_0\) 是常数投影，\(Q\) 是这两个状态的反对称一维投影。取 \(\eta=d^{-2}\) 和固定 \(\gamma>0\)，则
\[
 T_t=(1-e^{-\eta t})P_0+e^{-\eta t}[I+(e^{-\gamma t}-1)Q].
                                                                  \tag{ST44}
\]
每个实 \(t>0\) 逐点严格正，首根单，\(K_t=1+(d-2)e^{-\eta t}+e^{-(\eta+\gamma)t}\)，奇动量热迹为 \(e^{-(\eta+\gamma)t}\)。给 ST26 接受后只剩前两个状态且两端相同。把 \(P_0\) 项视作以速率 \(\eta\) 刷新均匀状态，余下部分只在同一块内演化。给定从块中某点出发并回到该点的半弧，刷新概率至多 \(2(e^{\eta s}-1)\)，因未刷新且回到同点的概率至少 \(e^{-\eta s}/2\)。两半弧上即使检查连续时间也以概率 \(1-O_s(\eta)\) 留在原块。普通圆给这个块的单片概率为 \(O_s(1/d)\)。这里没有四维共同换轴或 Wilson 作用，说明仅有逐时正半群和 ST19 量级不能排除驻留。它也允许固定真实时长 \(s\) 不随 \(d\) 变化。

### 6.2　两条和三条长边

在 [同轮 H1–7](math_tools/handoffs/2026-12-15/physical-hodge136/README.md) 的假设和较慢增长范围下，还可把 ST33–42 用在两条或三条长轴上。记 \(V=\prod_i L_i\)，长轴数 \(d=2,3\)，短轴给零标记。以 H3 的正项 \(\pi^{(d)}_0\ne0\) 给 H4 的主项统一正下端，任意固定物理动量紧集内的非零长轴整数行热重均为 \(\asymp V\)。上端由 H3 的第一展开及 \(|c_j^{(d)}|\le j^d\) 直接给出。取第一长轴为奇数的纵标记，能在长轴动量盒中取 \(\asymp V\) 个，故 \(M_t\gtrsim V^2\)。H7 给 \(\lesssim V^2\)。于是此处将 ST19 的 \(\kappa\) 取为 \(V^2\)，ST40 的 \(L\) 改为 \(V\)。由 H1 及 T6，
\[
        V\epsilon_\circ\lesssim V^2\epsilon_n^{0.48}
                               +V^3\epsilon_n\to0 .
\]
故此范围的每一个指定小动量也可用**两张独立去框的片**做 ST41。三条空间标记全零的量在 H4 要另扣一次 \(h_m\)。ST23 仍给任一固定离零窗的压缩，不对全零行内趋零的 \(h_m\) 个副本作同样断言。

### 6.3　物理检验与尚缺的一步

* 本文在 [VI §7](math_tools/handoffs/2026-12-15/physical-visible135/README.md) 和 [MX §9](math_tools/handoffs/2026-12-15/physical-mixing136/README.md) 所列的对照下使用。紧致 \(U(1)\) 的弱裸耦合对照与三份独立副本在所列固定盒提取下已有热弦亏量，不能预设满足普通 S1 和 ST19。自由 Maxwell 的纵向单光子 \(E=2\pi/x\) 在 \(x=Y\) 有 \(YE=2\pi\)，在 \(Y\) 固定、\(x\to\infty\) 时 \(YE\to0\)。两者都不满足这里由同一历史导出的全部增长条件。尚未从邻接原场估计分开所有紧 \(U(1)\) 历史和目标群。
* 若四维共形候选在固定形状同比放大后给出有限的真空归一热迹且有正能级，便无本页的 \(K_R\sim h\to\infty\)。此为对 Banks–Zaks 及热边界 \(\mathcal N=4\) 类比所需的条件检验，没有假定其非微扰谱，更没有用 \(SU(2)\) 群名本身排除其他红外行为。
* 固定物理 \(Z_c=1/T_c\) 的三维 Ising 解禁闭临界问题在 \(u_m\to\infty\) 时给 \(Z_c/u_m\to0\)，不在这些形状内。本文不从这种固定热圆的公共号推断真空隙。

P1b 的分支现在要求**普通和筛选路径在任意选时的完整商片上都几乎分开**。即使只找一种取时规则的一对相容桥，使 ST30 的亲和度比其上端大无界倍，也足以截断这条历史。ST31、ST32 为其他可检验的方向。当前没有给足这种原四维反向量，未得真实 S1、单尺度 32 初值或共同正隙。

### 6.4　复算

在项目根运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -B math_tools/handoffs/2026-12-15/physical-stay136/check.py
~~~

[脚本](math_tools/handoffs/2026-12-15/physical-stay136/check.py) 对 36 个连续正核族检查首达、预解、单端和双端界、杀死后的谱序及整张谱的转移，含独立中心、非恒真空、非实动量和全群去框。另按整数原权与有理接受率枚举 \(8^4\) 条路径，逐个商类核对 ST42 闭链约束，并查 ST44。共 3,033,540 个标量比较或路径计数，浮点部分以 \(2\cdot10^{-9}\) 为相对加绝对容差。有限测试没有证明渐近估计，也没有生成四维生产链。
