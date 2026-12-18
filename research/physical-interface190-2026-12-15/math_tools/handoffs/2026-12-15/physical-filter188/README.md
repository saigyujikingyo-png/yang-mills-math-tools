# 第 188 轮狄拉克　从原实热谱到一只四维小盒的作用卷积

2026-12-18。编号 DFL。接[原式 (29)、(54)–(60)](../physical-stride168/INPUT.md)、[DMM6–11](../physical-moment185/README.md)、[DPL1–4、54–56](../physical-pulse186/README.md)、[DCR9–14、25–34](../physical-current187/README.md)、[SS4–6](../physical-sheet186/ORBITS.md)、[SS10–13](../physical-sheet186/JUMP.md) 和 [CG1–4、13–18](../physical-crossing187/PROBE.md)。

## 短报告

**一只盒，一条频率轴。** 在四维普通 \(SU(2)\) Wilson 的 S1 同史无界支上，记 \(x=\beta S/L^2\)，\(A\) 为原 \(t\) 向两片硬号，\(p_i=P(A=i)\)，\(Q=1-E\|E[e_A\mid x]\|^2\)，\(G=(\log X)^{4/3}\)。取每向各半周的盒 \(B\)，把**正面起点**在盒内的作用按同一个 \(\beta/L^2\) 计作 \(y\)。令
\[
 \sigma_i=\mathcal L(y\mid A=i),\qquad d_i=\frac{d\,\sigma_i^{*16}}{dz}.
\]
卷积只用这一张真条件表。实际十六块围成原圆、相邻块共用边，证明没有把实场重抽成独立的十六份。定义非负次密度 \(v_i\) 的最小错质量
\[
 \mathfrak B(v)=\int_{\mathbb R}
        \left(\sum_i p_i v_i(z)-\max_i p_i v_i(z)\right)\,dz.
\]
不对删减过的行归一。任取固定 \(0<\alpha<1/2\)，有常数 \(C_\alpha\)，使
\[
 \boxed{\qquad
    \mathfrak B\big((d_i-C_\alpha/G)_+\big)
                      \le C Q+C_\alpha X^{-1+\alpha}.
 \qquad}
\]
因此可先取任一 \(a_X\to\infty,\ a_X=o(G)\) 代替未知的截除常数。若尚有固定正错质量，\(Q\) 就有固定正下端。也可在每行任选许多碎片，只要先验平均总长 \(o(G)\)，该区内未削减的错质量有正下端就够。**无需作用二阶矩或密度形状。**

只测 \(|t|\le\nu\le1\) 时，以 \((\widehat\sigma_i(t))^{16}\widehat g(t/\nu)\) 反演 \(d_{i,\nu}\)，其中 \(g(z)=3\operatorname{sinc}^4(z/4)/(8\pi)\)。用 \(v_i=(d_{i,\nu}-a_X\nu/G)_+\)。若 \(\mathfrak B(v)\ge b>0\)，则 \(Q\ge c_b\exp(-C_b/\nu^2)\)。原方向号在给表时保留，不须补第三只半圈。固定 \(\nu\) 即给固定下端。

**为什么可用这张表。** 对每根物理轴，沿它把一周对半切。允许只标记部分横向区域。每一步把标记的磁面全记在起片，实权仍按两端各半。这样在复步的右边留出了同一只原实传递的二次型。用它同时控制正向和伴随幂，再把一张只占八分之一周的两片号窗在半周内移动。除 \(O_\alpha(X^\alpha)\) 个号外，带号的复半圈核到**实号的同一只秩一方向**的 Hilbert–Schmidt 平方误差至多
\[
 C_\alpha(1+t^2)e^{-ct^2}/G+C_\alpha X^{-c_\alpha}
          \qquad (|t|\le C_0\sqrt{\log X}).
\]
普通实谱窗也能同时压住这些复核。由此相邻两块给本轴号后的相位协方差只付上式，实轴密度误差为 \(O_\alpha(1/G)\)。四次对折换轴时只在总变差上另付 \(O(Q)\)。第 5.3 节把 CG 的局部插入搬到总作用频率。第 6 节另给不依赖 \(Q\) 的**普通圆对电缝的整圈作用比较**，保留固定号的分量。第 7 节给一个在所有频率上都很准、在整条实轴上却判错的有限表。

**整圆作用何时读不出中心扭转。** 若 \(Q\to0\)，给原号和任意留固定正余长的时间带记录 \(Y\)，普通圆的 \(x\) 可用总长 \(o(X)\) 的任意碎片名单以趋一概率报中，则 \((x,Y)\) 与带缝的 \((x_g,Y)\) 在整轴总变差上趋同。这个结论对所有解码器成立，报告段可绕满全部空间。小盒表本身也能检验这个名单前提，见 DFL51–53。同一缝却能从贯通整个时间的伴随管中读出。这里比较两种原 Wilson 圆，未把缝号当成普通号的稳定子。

尚未证明原史上 \(\mathfrak B(v)\) 的正下端或上述名单前提。即使给出前一项，沿原式 (29) 仍需控制同一时刻的七批剩余相关。没有推出单尺度 32 或物理质量隙。

## 1　真圆、原号与分割

沿 [EC1–4](../physical-echo174/SETUP.md)、[B1–3、11–12](../physical-bands140/README.md)、[DY1–7](../physical-energy180/README.md)。指定相、同一裸历史和提取、首根一份、全部动量、通量、整数重数、完整 Gauss 迹、真实短时热尾及共同四体积减法保留。先定有限物理前缀、布局、精度和所需分母，充分晚参考外盒内取相容细格，扩外盒后才增物理层。\(K_j\) 是空间 \(u_j(4,8,32),\ u_j=2^j u_0\) 的首根归零热表，分析用四边 \(16u_j\) 的普通工作方圆，物理周长作一。
\[
 \begin{gathered}
 X=K_j(1)^2/K_j(2)\to\infty,\quad
 X\left[K_j(1)K_j(3)/K_j(2)^2-1\right]=O(1),\\
 La_{\rm lat}=16u_j,\quad 8\mid L,\quad V=L^4,\quad L\ge X^4,\quad
 \beta\to\infty,\quad\beta=O(\log L),\qquad
 \ell=\log X,\quad G=\ell^{4/3}.
 \end{gathered}\tag{DFL1}
\]
正边底为单位四元数概率 Haar，反边读逆，实部为基本半迹，每张正面计一次。起点 \(z\) 的 \(\mu\nu\) 面顺序取 \(+\mu,+\nu,-\mu,-\nu\)，\(\mu<\nu\)。写
\[
 S=\sum_p(1-\Re U_p),\quad dP=e^{-\beta S}dU/Z,\qquad
 x_D=\frac{\beta}{L^2}\sum_{\operatorname{base}(p)\in D}(1-\Re U_p),
 \quad x=x_{\rm all}.
 \tag{DFL2}
\]
\(D\) 的每轴为全周或 \([0,L/2)\) 的平移，端点均按整数起点。分一轴只在这一轴还是全周时做。每张面至多接触一个开半圆的内部。分界片的全部切向磁面按起点给后段。空间截边的正面若伸出 \(D\)，仍按起点计。所需原边最多多出一格。尤其 \(B=[0,L/2)^4\) 在 CG3–4 中四向都有固定余量。记 \(y=x_B\)。与 [DMO2–5](../physical-mode182/README.md) 的格胞均分不同，本页的 \(x_D\) 不另除体积分数，也不用面对称反射来断言两半给端片后同分布。

\(A=a(Z_{-L/8},Z_{L/8})\) 为 B11 对称原号，片上读全部切向边。用置换坐标搬同一函数到法向 \(d\) 记 \(A_d\)，\(A_t=A\)。若把 \(A_d\) 再一起平移，以下同一换号界仍成立。\(l\) 为给 \(x\) 的后验众数，同票取最小，零质量处任补。写
\[
 \begin{gathered}
 M=X+O(1),\quad 3/(4M)\le p_i=P(A=i)\le5/(4M),\quad
 \sum_i(Mp_i-1)^2=O(1),\\
 h=e_A,\quad \delta=P(l(x)\ne A)\le Q=1-E\|E[h\mid x]\|^2\le2\delta,
 \qquad P(A_d\ne A)\le2\delta .
 \end{gathered}\tag{DFL3}
\]
最后一式只因两次对同一 \(x\) 用同一个 \(l\)，轴置换和平移都保 \(P,x\)。不假定不同法向的号逐场相同。

七批 \(K=Q_0Q_1Q_2Q_3Q_2Q_1Q_0\) 保单根六钉内积。仍用同两份同参独立原场、预定中央色内各对同名边分别保两根六钉内积之和，按 (29) 取原序减换序。对 \(n\ge1\)，
\[
 C_h(n)=\langle h,K^n h\rangle-\|E[h\mid x]\|^2,\qquad
          0\le Q-C_h(n)\le C(1-\Gamma_n).
 \tag{DFL4}
\]
\(m_A\) 是平稳辅助扩散 \(\exp[-v\beta^{-1}d_P^*d]\) 首末失配首次到 \(1/4\) 的正整数。在 \(n=m_A\) 上须另控 \(C_h(n)\)。下文的真条件卷积只用于计算标量积分，不改变这两根路径。

## 2　复步直接控制实谱方向

### 2.1　磁面相位留在起片

固定一轴 \(d\)，作实际正传递。一步实权按跨片面整份、两端磁面各半。\(W= T(\beta)/\xi_0\) 为首根归一的原步，\(W_v=e^{cv}W^{vL}\)，\(c\) 取 DY3，\(\mathcal X=\operatorname{Tr}W_1=X+O(1)\)。无下标的 \(W\) 和带下标的 \(W_v\) 分别表示单步收缩和调平段核。沿 DCR10 在 Gauss 空间写
\[
 0\preceq W=q_0^{-1} A_m D_e A_m\preceq I,\qquad
 0<A_m\le1,\quad 0\preceq D_e\preceq I,\quad
                       0\le-\log q_0\le C L^3 .
 \tag{DFL5}
\]
\(A_m\) 是磁半权，\(D_e\) 是逐边除去实平凡根的电卷积。点规投影与这些因子各自对易。

给每步同一张横向面系数表，记电系数绝对值上端为 \(b\)，磁系数实数任意。乘相位 \(e^{it x_D}\) 时二者为所选起点的指标。记 \(C\) 暂为带相位的首根归一单步，核第一坐标为起片。电系数施于该步电面，磁系数**只在起片乘一次**，实磁半权照旧。于是 \(|C|\le W\) 逐点，\(\|C\|\le1\)。由 DCR9–12，对 \(|t|b\le\epsilon_0 L^2\)，
\[
 C=V_m T^*J T,\qquad T=q_0^{-1/2}D_e^{\theta/2} A_m,\qquad
 V_m^*V_m=I,\quad\|J\|\le1,\quad
 \theta=1-C_*t^2 b^2/L^4\ge1/2 .
 \tag{DFL6}
\]
这里 \(T\) 为分解因子。\(V_m\) 仅含起片磁相位，\(J\) 由真实面卷积的复根给出。若 \(b=0\)，则 \(\theta=1\)。同一归一在实裸点冻结。没有对虚耦合点的热迹作前提。

对单位向量 \(u\)，给 \(A_m u\) 的电谱测度在零补至概率，用凹性和一处实切线，
\[
 \|T u\|^2\le q_0^{-(1-\theta)}\langle u,Wu\rangle^\theta,\qquad
 \langle u,Wu\rangle^\theta\le1-\theta\langle u,(I-W)u\rangle .
 \tag{DFL7}
\]
令 \(D=I-W\)，\(a=q_0^{-2(1-\theta)}-1\)。对 \(t^2 b^2\le L\)，\(a\le C_1 t^2b^2/L\)，由 DFL5。故
\[
 \boxed{\quad \theta D\preceq I-C^*C+a I,\qquad
                  \theta C D C^*\preceq I-CC^*+a I .\quad}
 \tag{DFL8}
\]
确实 \(\|Cu\|^2\le\|T\|^2\|Tu\|^2\) 给第一式。第二式以 \(C,C^*\) 夹首式，用 \(R-R^2\preceq I-R\) 于 \(R=CC^*\)。它没有假设 \(C\) 正规。若起末各放一半相位，首式中被实谱控制的是**再乘了末片相位**的向量，此处不直接适用。

### 2.2　两端在同一只实窗里

令 \(E_H\) 在本节表示 \(W\) 的根 \(\le e^{-H/L}\) 的投影，\(1\le H\le L\)，包括零根。因 \(D\succeq H E_H/(2L)\)，对任何 Hilbert–Schmidt 核 \(R\)，用 DFL8 首式于 \(C^jR\) 的每列，次式于 \((C^*)^{j-1}R\) 的每列，逐步相减得
\[
 \sum_{j=1}^{L}\big(\|E_H C^j R\|_2^2+
                    \|E_H(C^*)^j R\|_2^2\big)
          \le C_2\frac{L(1+t^2 b^2)}{H}\|R\|_2^2 .
 \tag{DFL9}
\]
核的 \(\|\cdot\|_2\) 为 Hilbert–Schmidt 范数。次式从 \(j=1\) 起，首式可从零起。每项换成 \(e^{cj/L}C^j\) 后只改常数。

对 \(k=L/2,\ m=L/8\)，令 \(\mathcal B=e^{ck/L}C^k\)，\(P_0={\bf1}_{\{\lambda\ge-1\}}\)，\(W_1\) 的根写 \(e^\lambda\)。[B1](../physical-bands140/README.md) 在实际 \(d_0\asymp K_0\ell^{-1/3}\) 的短时热尾给，先取 \(K_0\) 大，后取 \(\kappa>0\) 小，
\[
 H=\kappa G,\qquad
 \operatorname{rank}\big((I-P_0)(I-E_H)\big)\le C X^{1/4}.
 \tag{DFL10}
\]
确实尾根的 \(\sum_{\lambda<-1}e^{d_0\lambda}\le C X^{1/16}\) 按 DMM6，计数只再乘 \(e^{d_0 H}\)。没有在 \(H^{-1}\) 取迹上端。DFL9 中取 \(R=C^m\)，平方范数由核模支配至多 \(C X\)，对 \(1\le j\le k-m\) 用 \(\|E_H C^k\|_2\le\|E_H C^{m+j}\|_2\)。伴随同理。中间窗只付秩，故
\[
 \boxed{\quad
 \frac{\|\mathcal B-P_0\mathcal B P_0\|_2^2}{\mathcal X}
                   \le C_3\,\frac{1+t^2 b^2}{G}.
 \quad}\tag{DFL11}
\]
在 \(t^2 b^2>L\) 时右侧已大，逐点支配即可。没有标频率的实窗 \(P_0\) 同时适用于所有这些系数。与 DCR28 的逐频奇异方向不同，DFL11 的两端都取原实热根。若表保某个对称扇区，该推导可逐扇区使用，但一般不把 \(\|R\|_2^2\le CX\) 自行换成扇区实迹。DCR14 的对易扇区仍可直接用。

要接回 DPL54 的对称磁半相位，记 \(V_m^{1/2}\) 为用真实磁相位指数的一半所作的乘子。相应复步是 \(V_m^{-1/2} C V_m^{1/2}\)。对 DCR2 的 \(B_t\) 在本节把频率换成 \(2t\)，则
\[
 B_t=V_m^{-1/2}\mathcal B V_m^{1/2},\qquad
 P_t=V_m^{-1/2}P_0 V_m^{1/2},\qquad
 \|B_t-P_tB_tP_t\|_2=\|\mathcal B-P_0\mathcal B P_0\|_2 .
\]
所以只需给原实窗显式乘上已知的端片相位。这里没有证明对称半圈能直接用未旋转的 \(P_0\)，也没有将 DFL11 的对数误差充作 DCR34 的任意幂误差。

## 3　把实窗压到每号的真主方向

### 3.1　一张短号窗可以在半周内移动

仍取 \(k=L/2,\ m=L/8\)。先给判别函数 \(a\) 用原 B11 号。\(H_{v,i}=W_v\circ{\bf1}_{a=i}\)，乘号为逐点乘法。由 B3、B11、SS4–5、SS13 及 DMM7–8，除去 \(O(1)\) 个号，取 \(H_{1/4,i}\) 的非负单位主向量 \(f_i\)，\(P_i=f_i f_i^*\)，有
\[
 \begin{gathered}
 \sum_i\left(\|H_{v,i}-P_i\|_2^2+
              \sup_{0\le s\le1}\|(W_s-I)f_i\|^2\right)\le C_v ,
                 \quad v=1/8,1/2,\\
 \sum_i\|H_{d_0,i}-P_i\|_2^2\le C_\alpha X^{\alpha/4},
       \qquad d_0=\lceil K_\alpha L\ell^{-1/3}\rceil/L .
 \end{gathered}\tag{DFL12}
\]
向量项只求好号。第二行由 \(\sum_i\|H_{v,i}-H_{1/4,i}\|_2^2=\|W_v-W_{1/4}\|_2^2\)，B1 先取 \(K_\alpha\) 大。若用 SS12 筛后的等变 \(F\) 做同件事，固定间距的结论不变，异常号添进常数。所有实际格步的 \(W_s\) 仍取真核。非整步的上确界只在实本征值上用。

记 \(B_{j}=e^{cj/L} C^j,\ K_{j,i}=B_j\circ{\bf1}_{a=i}\)，相位沿 \(d\) 齐次。对每个整数 \(m\le j\le2m\) 有与频率无关的误差 \(e_{ij}\) 满足
\[
 \|K_{k,i}-B_j K_{m,i} B_{k-m-j}\|_2\le e_{ij},
                         \qquad \sum_i e_{ij}^2\le C .
 \tag{DFL13}
\]
确实比较两票 \(a(Z_0,Z_k)\) 与 \(a(Z_j,Z_{j+m})\)。第一票由 SS4 与 B11 距 \(A_d\) 错率 \(O(1/X)\)，第二票由 B12 与 B11 同阶，常数不随 \(j\) 变。对每号，取两票的指标不同在这段上的无相位受限真核 \(M_i\)。相位乘积在未切的同一桥上，差核逐点模至多 \(M_i\)。因为段长正好是半周，\(\|M_i\|_2^2\le\int M_i W_{1/2}\) 等于或小于 \(\mathcal X\) 乘该号的真实错率。取 \(e_{ij}=\|M_i\|_2\)，对每次不一致只计两号。无须所有 \(j\) 同时正确。

记 \(\eta=X^{-\alpha/8}\)。由 DFL3、12–13，保留一批号 \(\mathcal J\)，删去 \(O_\alpha(X^\alpha)\) 个，使每一保留行
\[
 \begin{gathered}
 |\mathcal X p_i-1|+\sup_s\|(W_s-I)f_i\|
     +\sum_{v=1/8,\,1/2,\,d_0}\|H_{v,i}-P_i\|_2\le C\eta,\\
 \frac1{m+1}\sum_{j=m}^{2m} e_{ij}^2\le\eta^2,\qquad
   \mathcal X\,E|{\bf1}_{a(Z_0,Z_k)=i}-{\bf1}_{A_d=i}|\le\eta .
 \end{gathered}\tag{DFL14}
\]
最后一项用 SS4。任意固定有限多布局、轴置换、平移和反读可共用一批保留号。所有筛选都在实点，未对频率求并。

用 \(H=\kappa_\alpha G\)，再减小 \(\kappa_\alpha\) 使 \(e^{H d_0}\eta\le\sqrt\eta\)。在 DFL13 先左投 \(E_H\)，余下右因子算子范数有界。平方后对所有 \(j\) 平均，DFL9 取 \(R=K_{m,i}\)。求另一端时对 DFL13 取伴随，\(k-m-j\) 也从 \(m\) 到 \(2m\)。因此
\[
 \|E_H K_{k,i}\|_2^2+\|K_{k,i}E_H\|_2^2
     \le C_\alpha\left(\frac{1+t^2b^2}{G}\|K_{m,i}\|_2^2+\eta^2\right).
 \tag{DFL15}
\]
此处 \(t^2 b^2\le L\)。把窗口放在内段再移动，使初始的平方范数是**一号**的，且不必知道 \(L\) 个步长上每一个起始向量的误差。

### 3.2　慢根中与 \(f_i\) 正交的部分

下述逐点支配也会用于电缝。令 \(Z=(I-P_i)K_{k,i}\)，\(\mathcal D_i=W_{d_0}-H_{d_0,i}\)。\(\mathcal D_i\) 是非负核，算子范数至多 \(e^{cd_0}\)，\(\|\mathcal D_i f_i\|\le C\eta\)。由 \(|K_{k,i}|\le H_{1/2,i}\)，
\[
 |Z|\le H_{1/2,i}+P_i H_{1/2,i}
 \le 2P_i+R_i,\qquad R_i\ge0\text{ 逐点},\quad\|R_i\|_2\le C\eta .
 \tag{DFL16}
\]
最后一项可取两处以 \(P_i\) 替换后的核差逐点绝对值之和。先把 \(W_{d_0}=H_{d_0,i}+\mathcal D_i\) 代入，再对 \(\mathcal D_i\) 逐点取模，
\[
 \begin{split}
 0\le \operatorname{Tr}Z^*W_{d_0}Z
 &\le \|H_{d_0,i}-P_i\|\|Z\|_2^2+
      \langle 2P_i+R_i,\mathcal D_i(2P_i+R_i)\rangle_{\rm HS}
 \le C\eta,\\
 \|(I-E_H)Z\|_2^2&\le C e^{H d_0}\eta .
 \end{split}\tag{DFL17}
\]
第一行用 \(P_i Z=0\)，第二行只用实热谱。没有对 \(\mathcal D_i\) 断言半正定。由 DFL14 在 \(s=1/2\) 取值，\(\|E_H f_i\|\le C\eta\)。故高根部分由 DFL15 支付。对 \(K_{k,i}^*\) 因 \(a\) 对称仍有 DFL16。令
\[
 \begin{gathered}
 H_i=H_{1/2,i},\qquad
 z_i(t)=\frac{\langle H_i,K_{k,i}\rangle_{\rm HS}}{\|H_i\|_2^2},
 \qquad |z_i(t)|\le1,\\
 \boxed{\quad
  \|K_{k,i}-z_i(t)H_i\|_2^2+
  \|K_{k,i}-z_i(t)P_i\|_2^2
   \le C_\alpha\left(\frac{1+t^2 b^2}{G}\|K_{m,i}\|_2^2+\sqrt\eta\right).
 \quad}
 \end{gathered}\tag{DFL18}
\]
先取 \(P_i K_{k,i} P_i\)，两余项平方和由上面两端的界给出。将其系数乘 \(H_i\) 只付 \(O(\eta)\) 二范，因系数模有界。最后 \(z_i(t)\) 为到 \(H_i\) 的最佳系数。允许系数表和频率按号选取，实向量不随它们变。作为实根压缩，可再把 \(P_i\) 换成 \(P_0 P_i P_0\)，因为 \(\lambda<-1\) 时 \(W_{1/2}\) 离一有固定距离，故 \(\|(I-P_0)f_i\|\le C\eta\)。

### 3.3　沿一轴的概率结论

令 \(D\) 沿 \(d\) 绕满，横向起点按 DFL2 选。切成 \(D_+,D_-\)，取 \(b=1\)。给端片 \(W_\partial=(Z_0,Z_k)\)，两份半圈独立，条件相位均值分别是 \(B_k(x_0,x_k)/W_{1/2}(x_0,x_k)\) 及其**对调坐标**的值。二者不取共轭。给对径票 \(a(Z_0,Z_k)=i\) 后，端片密度为 \(H_i^2/\|H_i\|_2^2\)，平方是逐点的。两份条件相位的均值均为 \(z_i(t)\)，各自的复方差恰等于
\[
       \frac{\|K_{k,i}-z_i(t)H_i\|_2^2}{\|H_i\|_2^2}.
 \tag{DFL19}
\]
两半的相位乘积误差由条件独立及 Cauchy 支付这个方差，**不用开根号**。令 \(\nu^d_{D,i}=\mathcal L(x_D\mid A_d=i)\)。DFL14 末项换回本轴原票只付 \(C\eta\) 的变差。写 \(\widehat\nu(t)=\int e^{itx}d\nu(x)\)，则
\[
 \left|\widehat\nu^d_{D,i}(t)-
                   \widehat\nu^d_{D_+,i}(t)\widehat\nu^d_{D_-,i}(t)\right|
 \le C_\alpha\left(\frac{1+t^2}{G}\|K_{m,i}\|_2^2+\sqrt\eta\right).
 \tag{DFL20}
\]
也可令两半用不同的横向实面权，沿 \(d\) 各自齐次，两个频率和两项费用按几何均值取。只在两端都含固定比例的受标时间边时才在下一节同时用高频衰减。

## 4　原作用的实轴密度

### 4.1　把长频带用真实时间边积掉

以下原方向 \(d\) 作时间。对所用每个固定正长的受标段，在其严格内部选择横向坐标均偶的时间边，去掉距受标横向边界及段边界两格以内的边。每个所选边的六面全被标记，网中互不共面，有 \(\ge c_1 V\) 根。给其它全部边，所选边条件独立，每根贡献为常数加 \(w/\sqrt V\)，
\[
 q_a(w)\propto e^{-w}\sqrt{w(2a-w)}{\bf1}_{0<w<2a},
           \qquad a=\beta|\text{六钉}|.
 \tag{DFL21}
\]
见 [DMO9–11](../physical-mode182/README.md)。好外部指至少半数 \(a\ge3\beta\)。坏时受标区域原作用至少 \(c_2 V\)，因为每只坏星至少花三。单位元半径 \(\beta^{-1/2}\) 的边箱给真配分下端 \(e^{-C V(1+\log\beta)}\)，故坏外部总概率至多 \(e^{-c\beta V}\)。此证对时间长为 \(2m\) 的普通短圆也成立，格体积只改固定倍数。带电缝且用普通分母时也成立，此时六钉和面缺损都用真缝号。可把缝移出网。

好根在固定区间有均匀正分量。关于 \(w/\sqrt V\) 的特征函数模至多 \(\exp[-c\min(t^2/V,1)]\)，由均匀分量的 sinc。故对固定的受标内段、固定号 \(i\)，
\[
 \|K_{m,i}\|_2^2\le C e^{-c t^2}+C e^{-cV}\qquad (|t|\le\sqrt V).
 \tag{DFL22}
\]
确实好外部在桥内先给网外边后得该衰减，实核用 DFL14。坏外部核的平方积分至多 \(\int W_{1/8} M_{\rm bad}\)，这正是在 \(2m\) 步真圆的未归一质量，至多 \(\operatorname{Tr}W_{1/4}\,e^{-c\beta V}\)。只取一次实闭路，不在给任意端片后断言坏外部稀少。

对全 \(D\) 或任一半 \(D_\pm\)，给 \(A_d=i\) 的特征函数还满足
\[
 \int_{|t|>T_0}|\widehat\nu^d_{D,i}(t)|\,dt
             \le C(e^{-c T_0^2}+e^{-cV})\quad(1\le T_0\le\sqrt V).
 \tag{DFL23}
\]
原票只读切向片，不碰网中时间边。在 \(|t|>\sqrt V\) 留两只好根用 Plancherel 和 Cauchy 支付 \(C\sqrt V\)，其它好根给 \(e^{-cV}\)。坏外部中留两根预定边，各自 \(w\) 密度上端 \(C(1+a^{-1})\)。原圆中 \(E a^{-2}\le C e^{12\beta}\)，由 [DPL70](../physical-pulse186/README.md) 给六钉的对面平行边后用三球弦球体积，带缝时同样用未归一积分。故两只预定边的特征函数乘积的绝对积分至多 \(C\sqrt V[1+a_1^{-1}+a_2^{-1}]\)。对坏事件用 Cauchy，连同 \(1/p_i\le C X\) 一并吸收。中间带的好部分直接给 \(e^{-ct^2}\)，无须乘 \(X\)。这些估计的常数可依固定几何，不能用于所选边数比例趋零的报告。

### 4.2　一次切分与四次切分

固定 \(T_0=B_0\sqrt\ell\)，\(B_0\) 取充分大。DFL20–23 与一维 Fourier 反演给每个 \(i\in\mathcal J\)
\[
 \boxed{\quad
 \left\|\frac{d}{dz}
    \big(\nu^d_{D,i}-\nu^d_{D_+,i}*\nu^d_{D_-,i}\big)\right\|_\infty
       \le C_\alpha/G .
 \quad}\tag{DFL24}
\]
这里及下文 \(d/dz\) 作用于测度时指 Lebesgue 密度。确实低频上 \((1+t^2)e^{-ct^2}\) 可积，\(T_0\sqrt\eta=o(G^{-1})\)。若只查 \(|t|\le\nu\le1\)，将差测度卷积概率密度 \(g_\nu(z)=\nu g(\nu z)\)，上端可改成 \(C_\alpha\nu/G\)。这步在零频附近直接积 DFL20，不另收高频项。

记 \(\nu_{D,i}=\mathcal L(x_D\mid A=i)\)。把换轴及各块平移的错误列为
\[
 r_i=\frac1{p_i}\sum_{\tau} E|{\bf1}_{A\circ\tau=i}-{\bf1}_{A=i}|,
 \qquad \sum_i p_i r_i\le C Q .
 \tag{DFL25}
\]
这里 \(\tau\) 列出四层切分及末端十六块移归 \(B\) 所需的固定有限个坐标置换、平移和它们的复合。每一变换保 \(x\) 和 \(P\)，故按 DFL3。任一同根变量 \(Y\) 的两张给号表变差至多对应的分项，分母都为 \(p_i\)。

对 \(D\) 先把条件号换到法向 \(d\)，用 DFL24 后将两个条件号换回。于是 \(\nu_{D,i}-\nu_{D_+,i}*\nu_{D_-,i}\) 是一项变差 \(\le C r_i\) 的差加一项密度上端 \(C_\alpha/G\) 的差。对 \(t,x_1,x_2,x_3\) 顺次执行，最后平移十六块。每次只换一个因子，其它因子都取概率测度。设
\[
 \rho_i=\mathcal L(x\mid A=i),\qquad \sigma_i=\nu_{B,i}.
\]
则对所有保留行，在同一张原表上有
\[
 \boxed{\quad
 \rho_i-\sigma_i^{*16}=R_i+f_i^{\rm err}(z)\,dz,\quad
 \|R_i\|_{\rm var}\le C r_i,\quad
 \|f_i^{\rm err}\|_\infty\le C_\alpha/G,\quad
 \|f_i^{\rm err}*g_\nu\|_\infty\le C_\alpha\nu/G
                       \quad(0<\nu\le1).
 \quad}\tag{DFL26}
\]
\(R_i\) 此处为有符号测度。每个卷积的概率因子都不放大左列和右列各自的界。末式在每个 DFL24 差项上单独平滑，右边**没有**按十六份各加一次噪声。DFL26 的分解本身不随 \(\nu\) 变。没有把相邻子块给号后当作独立，也没有将各方向的条件律不付费地叠加。

## 5　只有一条频率轴的读号检验

### 5.1　把误差从各行密度底部扣掉

任意可积非负 \(v_i\) 给出一张次表，沿用原 \(p_i\)。对猜法 \(l_0\) 写
\[
 \begin{split}
 \mathfrak B(v)
  &=\inf_{l_0}\sum_i p_i\int_{l_0(z)\ne i}v_i(z)dz
    =\int\left(\sum_i p_i v_i-\max_i p_i v_i\right)dz,\\
 \mathfrak B(v)&\le
 \int\left(\sum_i p_i v_i-\frac{\sum_i(p_i v_i)^2}{\sum_i p_i v_i}\right)dz
 \le 2\mathfrak B(v).
 \end{split}\tag{DFL27}
\]
零分母处取零。逐点用概率向量的平方和介于最大元的平方与最大元之间。函数 \(\mathfrak B\) 对各输入逐项单调，整表先验加权一范误差 \(e\) 至多改变结果 \(e\)，直接用首个下确界式。

记 \(d_i=d\sigma_i^{*16}/dz\)。取 \(\lambda\ge C_\alpha/G\)，\(v_i=(d_i-\lambda)_+\)。由 DFL26，对每个保留行和任意可测 \(E_i\)，
\[
 \int_{E_i}v_i\le \rho_i(E_i)+\|R_i\|_{\rm var}.
 \tag{DFL28}
\]
先限 \(E_i\cap\{d_i>\lambda\}\) 再比密度。令 \(E_i=\{l(z)\ne i\}\)，删行用质量上端，便得
\[
 \boxed{\qquad
    \mathfrak B((d_i-\lambda)_+)\le C Q+C_\alpha X^{-1+\alpha}.
 \qquad}\tag{DFL29}
\]
若改成 \(v_i=d_i{\bf1}_{E_i}\)，\(E_i\) 是任意有界或无界碎片集，\(R=\sum p_i|E_i|\)，则
\[
 \mathfrak B(v)\le C Q+C_\alpha(X^{-1+\alpha}+R/G).
 \tag{DFL30}
\]
因为削去底部在所用集合内至多付 \(\lambda R\)，取 \(\lambda=C_\alpha/G\)。所有行可用不同的集合和远距中心。这里 \(R\) 是按原先验平均的 Lebesgue 长度。

### 5.2　固定或收缩的频窗

取 \(g(z)=3\operatorname{sinc}^4(z/4)/(8\pi)\)，\(\operatorname{sinc}u=\sin(u)/u\)，零点取一。按 DPL55，\(g\) 为概率密度，\(\widehat g\) 支撑于 \([-1,1]\)，\(P_g(|Z|>a)\le C(1+a)^{-3}\)。对 \(0<\nu\le1\)，
\[
 d_{i,\nu}(z)=\frac1{2\pi}\int_{-\nu}^{\nu}
 e^{-itz}\widehat\sigma_i(t)^{16}\widehat g(t/\nu)\,dt
                     =(d_i*g_\nu)(z).
 \tag{DFL31}
\]
相位可直接在原盒内测，也可用标记该盒面权的复核。给号后的分母必须是 \(\mathcal X p_i\)，用同一实裸点调平。在未归一的格积分中也可用 \(Zp_i\)。

令 \(T=\log(1/Q)\)。由 [DAC65–66](../physical-action184/README.md) 与 DPL56，在原 \(x\) 加独立 \(g_\nu\) 噪声后继续用 \(l\)，错率至多 \(C[e^{-cT}+(1+\nu\sqrt{1+T})^{-3}]\)。该输入用真实时间边的相对倾斜，容许任意可测解码集。把 DFL28 改用 DFL26 平滑式，且 \(Q\le e^{-cT}\) 对 \(c\le1\)，得
\[
 \boxed{\begin{split}
 \lambda_\nu\ge C_\alpha\nu/G\quad\Longrightarrow\quad
 \mathfrak B((d_{i,\nu}-\lambda_\nu)_+)
   &\le C_\alpha\{X^{-1+\alpha}+ e^{-cT}
                           +(1+\nu\sqrt{1+T})^{-3}\},\\
 \mathfrak B((d_{i,\nu}-\lambda_\nu)_+)\ge b>0
   &\ \Longrightarrow\quad Q\ge c_{b,\alpha} e^{-C_{b,\alpha}/\nu^2}.
 \end{split}}\tag{DFL32}
\]
第二行在首行前件和充分晚的格上使用。相应的碎片试验只需 \(R\nu/G=o(1)\)。缩窗扩大可覆盖长度，代价在第二行指数中。DFL4 给出每个真整数时刻的验收式，例如未平滑时
\[
 c\mathfrak B((d_i-\lambda)_+)-C_\alpha X^{-1+\alpha}
                  \le C_h(n)+C(1-\Gamma_n).
 \tag{DFL33}
\]

**有限精度。** 给 \(\widehat\sigma_i\) 在窗上误差上端 \(\varepsilon_i\)，先逐点投到复单位圆盘。十六次幂误差至多 \(16\varepsilon_i\)，反演密度误差至多 \(16\nu\varepsilon_i/\pi\) 加求积误差。真 \(0\le y\le12\beta L^2/16\)，故每行的频率 Lipschitz 常数至多这一上端，\(\widehat g\) 的用 \(\int |z|g(z)dz\)。在预选有限段求积时对 \(e^{-itz}\) 另收 \(|z|\)。将每个误差上端逐行从估计密度中扣去，再削底取正部，在预选段之外填零。由 DFL27 单调性得到严格的单侧证书。箱内常数下包络可用 \(|\partial_z d_{i,\nu}|\le\nu^2/(2\pi)\)。先验若有包围，直接下估 \(p_i v_i\)。这里需要原条件表的实际误差证书，不把有限数值容差当作 Wilson 历史的已知精度。

### 5.3　压力的有符号约束

用 [CG2–4](../physical-crossing187/PROBE.md)、[SS21–27](../physical-sheet186/RATES.md) 的等变号 \(F\)。与 \(A\) 同号名，至多添常数个例外。\(h_i^\circ=\mathcal X P(F=i)-1\)，\(b_{ig}=h_i^\circ\) 于 \(gi=i\)，否则 \(b_{ig}=a_{ig}\ge0\) 为一次跳的未归一量。\(g=0\) 包含全部 \(h_i^\circ\)。有 \(\sum_i b_{ig}^2\le C\)。由 CG4 取 \(16\) 份并投到和，
\[
 \left\|\sum_i b_{ig}\,\sigma_i^{*16}\right\|_{\rm var}\le C.
 \tag{DFL34}
\]
这里用 \(A\) 给的行也可行。\(P(A\ne F)\le C/X\)，用 \(p_i\ge c/X\) 换算，普通行与等变行的总变差**按号无权之和**至多常数。十六重积只放大十六倍，额外号任填。CG4 需要同史四向插入和固定长圆的换回，单凭一次矩无法代替。

DFL20、22 在反演前给每个切分的相位差上端 \(C_\alpha(1+t^2)e^{-ct^2}/G+C_\alpha X^{-c_\alpha}\)，\(|t|\le B_0\sqrt\ell\)。此处幂次余项乘 \(\sqrt X\) 后由 \(\sqrt X/G\) 吸收。DFL23 的证明在该区间外至 \(\sqrt V\) 直接给非常小的点态上端，更远处好外部还保 \(e^{-c V}\)。因而
\[
 \boxed{\quad
 \sup_{t\in\mathbb R}
 \left|\sum_i b_{ig}\,E[e^{itx}\mid A=i]\right|
 \le C_\alpha\{1+\sqrt{X Q}+\sqrt X/G\}.
 \quad}\tag{DFL35}
\]
对额外号只付常数。删行按 Cauchy 付 \(O(X^{\alpha/2})\)，换轴项因 \(r_i=O(1)\)、\(\sum_i r_i\le CXQ\)，付 \(C\sqrt{XQ}\)。故 \(Q\to0\) 时各个电角色及每张缝的带号和在总作用上均为 \(o(\sqrt X)\)，整条实频率轴一致。对任意有界可测函数 \(u\) 满足 \(|u|\le1\) 且支撑测度至多 \(R\)，同法直接用 DFL26，有
\[
 \left|\sum_i b_{ig} E[u(x)\mid A=i]\right|
       \le C_\alpha(1+X^{\alpha/2}+\sqrt{XQ}+R\sqrt X/G).
 \tag{DFL36}
\]

还有一项按全体号取绝对值的必要端。记
\(\Delta_\lambda=\sum_i p_i\int\min(d_i,\lambda)\)。在 DFL29 上把削去的行质量补回，按 DFL27 构造猜法，原十六卷积表的总错率至多 \(C Q+C_\alpha X^{-1+\alpha}+\Delta_\lambda\)。在 CG4 的和上取此猜法所报号的 \(b\) 的符号，每个号的损失至多两倍本行错率 \(e_i\)。用 \(\sum e_i^2\le\sum e_i\le C X\sum p_i e_i\)，得
\[
 \boxed{\quad
 \sum_i |b_{ig}|\le C_\alpha\left(1+X^{\alpha/2}
                   +\sqrt{X(Q+\Delta_\lambda)}\right)
       \qquad(\lambda\ge C_\alpha/G).
 \quad}\tag{DFL37}
\]
尤其若 \(Q\to0\) 且 \(\Delta_\lambda\to0\)，则包括**所有普通号的先验偏差绝对和**在内均为 \(o(\sqrt X)\)。对移动号数，DCR15 本已有直接界。DFL37 的额外信息在固定号内部，未主张单靠 \(Q\) 小就使 \(\Delta_\lambda\) 小。

## 6　电缝上固定号的整圆密度

### 6.1　允许一段任意原边记录

本节**不用 \(Q\) 小**。取 \(g\in\mathbf F_2^3\)，\(C_g\) 为片中心作用，\(E^-=(I-C_g)/2\)。用 SS15 的八个等间距重复窗，每窗长 \(v<1/8\)，例如 \(v=1/16\)，四个分离短票的布局先固定，再取相应分母的偶倍。窗号 \(A_j^\circ\) 在提升标架中取，\(A_8^\circ=g A_0^\circ\)，\(N_g\) 为相继窗号不同的次数。把缝放在最后的未读间隙。\(Y\) 是第一段 \([0,1/8]\) 内的任意原边记录，可含全部原场和私币。取普通圆 \(P\)、带缝未归一圆 \(\mu_g\)，分母均为普通配分。\(x_g\) 用带缝的**真实作用**，乘同一 \(\beta/L^2\)。定义以 \(Y\) 为值域的测度
\[
 \begin{split}
 q_{g,i}(dz,dY)&=\mu_g\{N_g=0,\ A_0^\circ=i,\ x_g\in dz,\ Y\in dY\},\\
 p_{g,i}(dz,dY)&=P\{F=i,\ gi=i,\ x\in dz,\ Y\in dY\}.
 \end{split}\tag{DFL38}
\]
\(F\) 是 SS12 的普通等变两片号。对 \(z\) 作 Fourier 变换，其它坐标保留为复测度。则
\[
 \boxed{\begin{aligned}
 \int_{\mathbb R}\sum_i
    \|\widehat q_{g,i}(t,\cdot)-\widehat p_{g,i}(t,\cdot)\|_{\rm var}\,dt
    &\le C/X,\\
 \sum_i\sup_z
    \|q_{g,i}(z,\cdot)-p_{g,i}(z,\cdot)\|_{\rm var}&\le C/X.
 \end{aligned}}\tag{DFL39}
\]
次行取连续的密度版本。因而每号积分窗可依 \(Y\) 改变，若任意 \(i,Y\) 所选总长至多 \(R\)，差的总变差至多 \(C R/X\)。这一最后的加强在下面以**该测度族的支配**证明，单凭次行的上确界次序不够。换为任一留固定正余隙的时间报告时，预取足够大的固定 \(n\) 份等距窗，留七个完整间距在报告外面，其余合为第一段。\(N_g\) 按这一套窗读，常数可依余隙。

### 6.2　不换错奇电角色

令 \(J_i\) 是一只长 \(v\) 的重复窗限制到 \(A_j^\circ=i\) 的实核，\(J_i(t)\) 是同一只窗加上起片分法的整段作用相位。仅此处用 \(F\) 的 \(P_i=f_i f_i^*\)、\(H_{d,i}\)。由 SS12–13、19 的证明和 DMM8，对于任意固定小 \(d>0\)，记
\[
 s_i=X^{-2}+\|J_i-P_i\|_2+\|H_{d,i}-P_i\|_2
                  +\sup_{0\le r\le1}\|(W_r-I)f_i\|,
             \qquad \sum_i s_i^2\le C_d .
 \tag{DFL40}
\]
异常号 \(P_i=0\)，补 \(s_i\) 一项一。只需通常的固定时热界。确实 \(J_i\) 与 \(H_{v,i}\) 的总平方差由一次窗内比票和 SS10 支付，正主向量的谱误差由 SS26 和 SS25 给出。若 \(gi=i\)，有 \(C_g f_i=f_i\)，\(E^- f_i=0\)。\(J_i(t)\) 与 \(C_g\) 对易，因同时翻转两端及窗内场保真面作用和同一号。\(C\) 亦对易。以下只求固定号。

置 \(a_0=1/8-v>0\)，\(K_i(t)=B_{a_0L} J_i(t)\)，对应先有空段再读窗，必要时在所有间距中同步改窗位。\(Y_j=E^- C^j J_i(t)\)，\(0\le j\le a_0 L\)。逐项模由实核支配，
\[
 |C^j J_i(t)|\le e^{-cj/L}W_{j/L}J_i\le P_i+R_{ij},
       \quad R_{ij}\ge0,\quad \|R_{ij}\|_2\le C s_i .
 \tag{DFL41}
\]
这里 \(c\ge0\)，用 \(W_{j/L}J_i-P_i\) 的模和 DFL40 即可。再左作用 \(E^-\)，用两份正上端平均，\(P_i\) 不动。于是 \(P_i Y_j=0\)，且 DFL17 的同一证明在固定 \(d\) 上给
\[
 \operatorname{Tr}(Y_j^*W_d Y_j)\le C s_i,\qquad
        \|(I-E_H)Y_j\|_2^2\le C e^{dH}s_i .
 \tag{DFL42}
\]
对 \(s_i\) 较大或异常的号可直接用 \(\|J_i\|_2\le C\) 与 \(W_d\) 算子上端。该统一范数来自固定 \(v\) 的 SS10 及普通单窗先验上端。注意这里无需为每步的坏窗额外求并。

设 \(u_j=\|Y_j\|_2^2\)。因 \(Y_{j+1}=C Y_j\)，用 DFL8 及 DFL42 得
\[
 u_{j+1}\le(1+C_1t^2/L-H/(4L))u_j+
                         C_2 (H/L)e^{dH}s_i .
 \tag{DFL43}
\]
把 \(\theta D\succeq H E_H/(4L)\) 直接代入。对 \(|t|\le B_0\sqrt\ell\)，任选 \(\varepsilon>0\)，先取充分大 \(K_0\)，再取充分小的固定相容 \(d\)，使
\[
 H=K_0(1+t^2+\log_+(1/s_i)),\quad
 K_0\ge 8 C_1,\quad a_0 K_0/8\ge1,\qquad
 d K_0\le\min(1/4,\varepsilon).
 \tag{DFL44}
\]
\(H=O_{B_0}(\ell)\le L\)。DFL43 的系数至多 \(1-H/(8L)\)。迭代 \(a_0 L\) 步，调平因子有界，得
\[
 \boxed{\qquad
      \|E^- K_i(t)\|_2^2
         \le C(e^{-a_0 H/8}+e^{dH}s_i)
         \le C_\varepsilon e^{\varepsilon t^2}s_i^{3/4}.
 \qquad}\tag{DFL45}
\]
\(s_i\ge1\) 时末式直接由统一范数。这里 \(d\) 的常数允许很大，须先固定它再循 DFL1 的限序。只按行选实谱门槛 \(H\)，未按行改换热史。正向的实耗散使奇电角色的余量每步衰减，保留 DFL43 末项的 \(H/L\) 才能避免相加出裸格长。

### 6.3　七段合用，第一段不要求中心不变

用 \(p'_{g,i}\) 暂记普通圆八个重复窗全报固定号 \(i\) 的相应测度。紧邻窗的空段按上一节选在读窗之前。对普通圆和带缝圆的第一段，都读任意 \(|\phi_i(Y)|\le1\)，令其受限相位核为 \(G_i\)。其余七段均用 \(K_i(t)\)。电缝闭合得到
\[
 \begin{split}
 \mathcal X\big(\widehat q_{g,i}(t,\phi_i)
                  -\widehat p'_{g,i}(t,\phi_i)\big)
 &= -2\operatorname{Tr}\big(G_i (E^-K_i(t))^7\big),\\
 \left|\operatorname{Tr}\big(G_i(E^-K_i(t))^7\big)\right|
 &\le C\|E^-K_i(t)\|_2^7 .
 \end{split}\tag{DFL46}
\]
这里 \(N_g=0\) 当且仅当所有窗报同一固定号。最后的空隙可以跨闭合点，用提升标架让第一段的记录远离缝。例如让第一窗前的空段在其起点处闭合，报告避开该截口。若报告含第一段两个端点，把闭合放到**第一段外**的一处空段，沿该未读空段移至报告的外侧端点，用第一段的标架读端点。等价地在迹中用 \(C_g\) 将最后一段的末片与第一段起片相接，第一段完全按普通代表读取。\(G_i\) 不必与 \(C_g\) 对易。第二式用 \(\|G_i\|\le C\)、两份 HS 和五份算子范数，每份算子范数至多 HS。即使第一段报告不保点规，也可先在全部片 Haar 空间写迹，其余七段保 Gauss 投影，故只用到第一段的 Gauss 压缩。

在一只留空段中应用 DFL22，窗口号只依赖指定端片，可在网外先确定，短圆时间改为 \(2/8\)。由真实网估计和 SS10，
\(\|K_i(t)\|_2\le C e^{-c_0 t^2}\) 对 \(|t|\le B_0\sqrt\ell\) 成立，\(c_0>0\) 不依 DFL44 的 \(d\)。取 \(3\varepsilon<c_0\)，保一份 HS 用该高频衰减，另六份用 DFL45，
\[
 \sum_{i:gi=i}\|E^-K_i(t)\|_2^7
   \le C e^{-(c_0-3\varepsilon)t^2}\sum_i s_i^{9/4}
   \le C_d e^{-(c_0-3\varepsilon)t^2}.
 \tag{DFL47}
\]
最后一步用 DFL40。普通圆 \(p'\) 换回 \(p\) 的全号失配至多 \(C/X\)，由 SS12–16。在未读的一段留时间边网，失配只读有限张切向片，故在 \(|t|\le B_0\sqrt\ell\) 这项的相位差也有 \(C e^{-ct^2}/X+C e^{-cV}\) 上端。所有上端对 \(\phi_i\) 一致。更高频直接对三张真表在未读段用 DFL23，按号求和时指标互斥。取 \(B_0\) 充分大使该尾至多 \(C/X\)。这证 DFL39 首式。

具体地，取 \(\lambda_Y\) 为普通记录和带缝记录两边缘之和，按 \(Y\) 分解关于 \(z\) 的有限测度。各频率的变差就是相应 Fourier 密度的 \(\lambda_Y\) 一范。由上述绝对积分和 Fubini，几乎每个记录上可反演，且
\[
 \sum_i\int\sup_z
       \left|\frac{dq_{g,i}}{dz\,d\lambda_Y}
             -\frac{dp_{g,i}}{dz\,d\lambda_Y}\right|d\lambda_Y\le C/X .
 \tag{DFL48}
\]
记录空间取原边等标准 Borel 空间，或先给全部段内边再推前。此式给 DFL39 次行和按 \(i,Y\) 选择碎片的结论。任意有固定正余隙的报告用 \(n\) 份布局时，在外面保留七个连续间距，其余 \(n-7\) 个间距的同号限制及记录并进 \(G_i\)。\(a_0=1/n-v\)，全部估计只改常数。

**总量核查。** 带缝圆余下的一次变号质量为 \(D_g/\mathcal X\)，多次至多 \(C/X\)，由 SS16、21。直接推前到 \((x_g,Y)\)，加和后对任意依 \(Y\) 选总长 \(\le R\) 的作用窗，得到
\[
 \left\|(\mu_g)_{x_g,Y}
      -(P{\bf1}_{gF=F})_{x,Y}\right\|_{{\rm var},\,{\rm 窗}}
       \le [D_g+C(1+R)]/\mathcal X .
 \tag{DFL49}
\]
若扣去真实一次变号推前，右端可删 \(D_g\)。DCR40 的整管辨缝仍成立，那里 \(Y\) 绕满时间。这里的 \(Y\) 留正余长，允许再读整圆作用，却只对其有限总长区域或有界 Fourier 测试给出小误差。没有把 \(C/X\) 的密度界积分到任意长的整轴。

### 6.4　从有名单的普通圆到任意整轴试验

在普通圆给 \(F,Y\) 后报一份可测集合 \(E_{F,Y}\subset\mathbb R\)，每份总长至多 \(R\)，允许按给定资料选择任意多个相离区间。令 \(e=P\{x\notin E_{F,Y}\}\)。对任意联合事件 \(D\subset\mathbb R\times\mathcal Y\)，从普通侧去掉移动号和未命中部分，再在带缝侧只留固定号、命中和 \(N_g=0\)。DFL48 于是给
\[
 \begin{split}
 P_{x,Y}(D)-(\mu_g)_{x_g,Y}(D)&\le P(gF\ne F)+e+C R/X,\\
 \boxed{\quad\|P_{x,Y}-(\mu_g)_{x_g,Y}\|_{\rm var}
                       \le C(Q+e+(1+R)/X).\quad}
 \end{split}\tag{DFL50}
\]
首行是对差测度的正部。普通侧总量一，带缝总量 \(\tau_g\le1\)，故总变差至多正部质量的两倍。移动概率用 DCR15，或在普通整体中心作用前后各用一次 \(l(x)\)，再付 \(F\) 与 \(A\) 的错率。没有放大一次跳号的未知质量。若只拿到普通条件表，允许以 \(A\) 代 \(F\) 报名单，失配并入 \(O(1/X)\)。

更一般地，名单可只在某个附加独立噪声 \(N\) 下报中 \(x+N\)。给 \(N\) 后把每份名单平移回去，逐次套首行再平均即可，左边始终是**无噪声**的真表。取 \(\nu\in(0,1]\) 及 \(N\sim g_\nu\)，或取 \(\nu=1\) 且无噪声，此时下式中的 \(d_{i,\nu}\) 改成 \(d_i\)。用
\[
 \lambda\ge C_\alpha\nu/G,\qquad
 \Delta_{\lambda,\nu}=\sum_i p_i\int\min(d_{i,\nu},\lambda),\qquad
 E_i=\{d_{i,\nu}>\lambda\}.
 \tag{DFL51}
\]
每份长度 \(\le1/\lambda\)。在 DFL28 的相应版本用 \(E_i\)，其左侧是 \(1-\int\min(d_{i,\nu},\lambda)\)。故 \(e\) 的噪声平均至多 \(\Delta_{\lambda,\nu}+C Q+C_\alpha X^{-1+\alpha}\)。不用 DFL32 中噪声下的解码稳定性。得到
\[
 \boxed{\quad
 \|P_{x,Y}-(\mu_g)_{x_g,Y}\|_{\rm var}\le
 C_\alpha\left(Q+\Delta_{\lambda,\nu}+X^{-1+\alpha}
                                      +\frac1{\lambda X}\right).
 \quad}\tag{DFL52}
\]
例如 \(\lambda=a_X\nu/G\)，\(a_X\to\infty\)，如果 \(\lambda X\to\infty\) 且 \(\Delta_{\lambda,\nu}\to0\)，再有 \(Q\to0\) 就给整轴总变差趋零。不能只因 \(d_{i,\nu}\) 光滑就删掉 \(\Delta_{\lambda,\nu}\)。这个判断在有共同已知平移时也不要求各号的中心彼此邻近。

取 \(g_j=1\)。用 [DCR37–40](../physical-current187/README.md) 的贯穿 \(t,j\) 两向、另外两向各宽 \(w\) 个顶点的伴随管选择器 \(B_*\in\{0,1\}\)。其普通侧与带缝侧错质量各至多 \(\varepsilon_w=C L^2e^{-(\beta-C\log\beta)w^2}\)。对任一只看作用及 \(Y\) 的解码器 \(0\le T\le1\)，
\[
 E_P|T(x,Y)-B_*|+
   \int |T(x_g,Y)-B_*|d\mu_g
 \ \ge\ 1-\|P_{x,Y}-(\mu_g)_{x_g,Y}\|_{\rm var}-2\varepsilon_w .
 \tag{DFL53}
\]
确实把 \(B_*\) 在两侧分别换成零和一，所余为 \(1-\int(1-T)d(P_{x,Y}-(\mu_g)_{x_g,Y})\)。可取 \(w=\lceil C'(1+\sqrt{\log L/\beta})\rceil\) 令 \(\varepsilon_w\to0\)。若 DFL50 或 52 右端趋零，则以 \((P+\mu_g)/(1+\tau_g)\) 为先验，任意这类猜法对管内位的错率至少 \(1/2-o(1)\)。这是有真普通表前件的不可恢复结论，未假设能从普通圆内部观测一张随机外缝。

## 7　为何保留密度底部和长度费用

### 7.1　所有频率都近，却能从精确总和读号

下面只反查由 Fourier 误差推出任意整轴解码的那一步。取素数 \(p\)，\(N=p^3\)，独立均匀的 \(J_1,\ldots,J_{16}\) 取 \(0,\ldots,N-1\)。令
\[
 S_0=\sum_{l=1}^{16}J_l\bmod N=u+p v+p^2w,\qquad
 A_*=w+uv\bmod p,\qquad
 Y_l=hJ_l+Z_l,\quad Z_l\ {\rm iid}\ N(0,1).
 \tag{DFL54}
\]
噪声独立于数字。\(A_*\) 均匀，任意十五份 \(Y_l\) 给 \(A_*\) 后仍为原独立律，因最后一个数字使模和均匀。对 \(x_*=\sum_lY_l\)，先将 \(x_*/h\) 取最近整数再模 \(N\)，所得号的错率至多
\[
 P(|N(0,16)|\ge h/2)\le 2e^{-h^2/128},
                   \qquad Q_*\le4 e^{-h^2/128}.
 \tag{DFL55}
\]
取 \(h\to\infty\)。相反给号的单块十六卷积在各号上完全相同，其未削减错质量为 \(1-1/p\)。其密度上端至多 \(C/N\) 当 \(h\ge1\)，因为第一份的等距高斯混合已有此上端，卷积其余概率不增加。取 \(X=p\) 时 DFL29 的削底后错质量为零。

更强地，所有十六维联合频率均有小误差。记 \(\chi_k(s)=e^{2\pi iks/N}\)，\(r_i(s)=p{\bf1}_{A_*(s)=i}\)。归一离散 Fourier 系数在零处为一。\(k\ne0\bmod N\) 时
\[
 \left|\widehat r_i(k)\right|=
 \left|p^{-2}\sum_{u,v=0}^{p-1}
 e^{2\pi ik[u/p^3+v/p^2+(i-uv)/p]}\right|\le p^{-1/2}.
 \tag{DFL56}
\]
若 \(p\mid k\)，先对 \(v\) 再对 \(u\) 求和必有一次消去。其余时矩阵 \(p^{-1/2}(e^{-2\pi i k u v/p})_{u,v}\) 酉，两侧向量模均一，Cauchy 即得。对任意实 \(t_l\)，每列 \(E[e^{it_l hJ_l}\chi_k(J_l)]\) 关于 \(k\) 的二范为一。两列 Cauchy，其余列模至多一，故
\[
 \left|E\!\left[e^{i\sum_l t_lY_l}\mid A_*=i\right]
                 -\prod_l E e^{it_lY_l}\right|
      \le p^{-1/2}\exp(-\tfrac12\textstyle\sum_l t_l^2).
 \tag{DFL57}
\]
连一维和的密度上确界误差也趋零。若先验完全均匀、各号全固定、所有 \(b_{ig}=0\)，则 CG4 代数约束亦相容。此例只是一张加法表，未给重复两片号、真实正传递或 Wilson 面律。它防止把 DFL24、35、39 中的频率或密度估计无费用改为整轴总变差。

### 7.2　相位不能随意替换

设两状态 \(W_*=(1-r)I+r{\bf1}{\bf1}^*/2,\ 0<r<1\)，\(J_*=\operatorname{diag}(1,-1)\)，\(u=(1,-1)/\sqrt2\)。相位步 \(C_*=J_*W_*J_*\) 与实步逐项模相同，且都与交换对易。却有
\[
       (I-W_*)u=r u,\quad C_*^*C_* u=u .
 \tag{DFL58}
\]
故 DFL8 首式对任何 \(\theta>0,\ a<\theta r\) 都失败。它是 DCR50 的反查，禁止以纯核模支配冒充实方向上的耗散。宽号保真与端片给号也不可互换。DFL13 对平移只按平均付误差，未将 \(O(1/X)\) 的概率乘回 \(L\)。

## 8　物理边界及复算

**反查。** 紧致 \(U(1)\) 各同向边同时平移一角 \(\delta\)，所有面和所有 \(x_D\) 不变，绕线相位增 \(L\delta\)。总作用不能读出这种平坦位。去规和谐和的 \(n_c=1,3\) 色自由 Maxwell 有 \(3n_c(V-1)\) 个实平方项，故 \(\operatorname{Var}x=3n_c(V-1)/(2V)\)。保留紧圆整数通量的三色 \(\varrho^{-3}\) 三迹比为 \(64/27\)，不代入 DFL1。按 [DCR51](../physical-current187/README.md)，纵长 \(x_b\)、横宽 \(Y_b\)，
\[
 a_{\rm lat}E=2\operatorname{arsinh}(\sin(\pi a_{\rm lat}/x_b)),\quad
 x_b E\to2\pi,\qquad \lambda_{\rm aux}^{(2)}=8\sin^2(\pi a_{\rm lat}/x_b).
 \tag{DFL59}
\]
先在固定盒细化。方盒 \(x_b=Y_b\) 增长给 \(Y_b E\to2\pi\)，固定 \(Y_b\) 后长 \(x_b\) 才给 \(Y_b E\to0\)。只长传递时间、空间固定则此能量不变。三色只改重数。固定形状共形示表 \(K(s)=1+3e^{-s/2}\) 的三迹差为 \(3e^{-1/2}(1-e^{-1/2})^2\)，可以同时有无隙物理极限。两味伴随 Banks–Zaks 的形式两圈式 \(2-40z\) 在 \(1/20\) 消失不判相。热边界 \(\mathcal N=4\) 的反周期自旋结构须随换轴搬运，超迹不能提供这里的正测度，积去物质后 DFL5–6 须重核。三维 Ising 解禁闭临界布局若固定热宽 \(Z_c=1/T_c\)，增长其它三轴时 \(Z_c/u_j\to0\)，固定裸 \(N_\tau\) 先细化又有 \(N_\tau a_{\rm lat}\to0\)，均未沿 DFL1 的正紧形状。原格的归一正弦余弦双模在首模和 \(k=\pi/2\) 处都可有逐点平方和 \(2/V\)，后者辅助二次根为四。裸 \(1/\beta\gg L^{-2}\) 不能乘 \(a_{\rm lat}^{-2}\) 就叫物理质量。没有删原式 (58) 的乘子导数、有序色括号或混合项，未对各项分别定号。

**复算。** 项目根运行下列命令，或在本目录执行 \(\texttt{python3 -IB check.py --lean}\)。

~~~sh
python3 -IB math_tools/handoffs/2026-12-15/physical-filter188/check.py --lean
~~~

[确定性程序](check.py) 依赖 Python 3、NumPy、SciPy 和已有 elan，读取 [DPL 程序](../physical-pulse186/check.py) 的原格表示与自由场核查。只用固定输入，在内存中做格场、矩阵、受限全路径、频率积分、有限表和反查。具体核对 864 个定向切分、48 只非正规复 Bessel 矩阵的 6,144 项耗散、3,897 条标记路径、270 次移窗、4,590 个反演点、1,000 组精确截除、72 个带非对称插入的真矩阵闭合、864 步有理迭代、3,072 个名单与双圆判别、45 个有限数字类及 540 组乘积相位。无新生产链或数据文件。[Lean 稿](Audit.lean) 在现有 4.32.0 的 Mathlib 缓存上把警告作错误，逐条核对 76 条标量定理的公理依赖，只许三个标准公理。形式核验限有限标量步骤。解析、谱论、中心闭合、原场条件核及限序由正文论证和注明的同史输入承担。

