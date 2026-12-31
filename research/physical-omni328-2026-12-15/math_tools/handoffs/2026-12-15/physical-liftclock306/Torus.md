# 薄横周期上单点绕圈的伴随集中

2026-12-30。四维各向同性纯基本表示 \(SU(2)\) Wilson 原圆，正边积概率 Haar，
\(S=\sum_p(1-\Re U_p)\)，正面计一次，四元数实部为半迹。全文均在给定的有限周期格和给定的 \(\beta\) 上。有用的先行稿为 [G9–33](../physical-gauge143/README.md)、[H5–16](../physical-heat144/README.md)、[U45–51](../physical-uniform147/README.md) 和 [DA53](../physical-audit149/README.md)。本页给出尺度与几何变更所需的证明。以下为待独立核查的解析结果。

## 1　结论

格子各轴长 \((M,A,B,N)\)，置 \(n=\min(M,A,B)\)。取任意固定 \(c_0>0\)，假设
\[
          n\ge c_0\beta^{1/12},\qquad N\ge c_0\beta^2.
\]
\(H_x\) 为从格点 \(x\) 起沿 \(M\) 轴正绕一次的原群积，\(\phi_x=\arccos\Re H_x\)。令
\[
 s=\lceil\beta^{17/100}\rceil,\qquad
 r=\lceil\beta^{7/40}\rceil,\qquad
 D=\lceil\beta^{19/100}\rceil,\qquad
 v(u)=\prod_{a\in(M,A,B,N)}\min(a,u).
\]
有常数 \(c,C>0\)，充分大的 \(\beta\) 上一致有
\[
 \boxed{\quad
 P\{\sin\phi_x>16M/s\}\le C\exp[-c\beta^{1/500}],\qquad
 \|\operatorname{Ad}H_x-I\|_{L^p}\le C_p M/s
          \quad(1\le p<\infty).\quad}                              \tag{HT1}
\]
对伴随矩阵取算子范数或 Frobenius 范数都成立。第一种范数逐点恰为 \(2\sin\phi_x\)。特别
\[
 \frac{\sqrt\beta}{M^5}\|\operatorname{Ad}H_x-I\|_{L^p}
     \le C_p\frac{\sqrt\beta}{s M^4}\le C'_p\beta^{-1/300}.
                                                                    \tag{HT2}
\]
所以 [#305](../physical-sequence305/Sequence.md) 所问的薄横周期伴随输入，在 \(M\le\beta^{0.1+\delta}\) 上满足，允许两条旁观横轴任意长短，无整除或奇偶条件。在 \(M\asymp\beta^{1/12}\) 上二范上端为 \(O(\beta^{-13/150})\)。HT1 在 \(16M\ge s\) 时平凡，以下只证 \(M<s/16\)。

关键是取扩散距离 \(s\) 时保留所有到达 \((jM,kA,lB,0)\) 的绕圈。把 \(j\) 取遍一段整数，可在角仅有 \(M/s\) 量级时得到常量阶的颜色迹损失。两条旁观横轴的绕数同时保留，产生恰好 \(1/v(s)\) 的费用。再在原周期用 DA53 扩张局部事件，避免为极长的未展开轴支付另一只圆的压强误差。

## 2　实际小面与截面内小面分别取阈值

下文用 \(m\) 记盒顶点数，\(E_Q\) 记盒边数，对应 G 稿的 \(M,E\)。取
\[
 b=\beta^{1/1000},\quad e=\beta^{-1/2}b,\quad
 d=\beta^{-11/50},\quad e_1=\beta^{-43/100},\quad
 L=\lceil\beta^2\rceil,\quad \tau=r^{-1}.
\]
将长度至少 \(2L\) 的轴分为顶点数在 \([L,2L]\) 的段，段间切开。其余轴保留完整周期，特别 \(M\) 轴永不切开。每只积盒 \(Q\) 的 \(m\le(2L)^4\)，\(E_Q=4m-O(m/L)\)。对 \(1\le u\le r\)，在此积盒取截断轴长之积仍为同一 \(v(u)\)。置
\[
        q=m/v(r)+m/L,\qquad J=(1+\log\beta)r^4/v(r).
\]
因 \(v(r)\ge c r\beta^{1/4}\)，有
\[
 \frac{r^2}{v(r)}=o(1),\quad
 v(r)e_1^2J\le C(1+\log\beta)\beta^{-4/25},\quad
 v(r)J^2/\beta\le C(1+\log\beta)^2\beta^{-1/40}.                 \tag{HT3}
\]
最后一项要保留 G28 中的 \(J^2/\beta\)，此处 \(J\) 可能远大于 \(b\)。另有
\[
 d_0=C e r^2/n,\qquad b^3d_0=o(d),\quad b^6 r d_0=o(1),\quad
 b^3 r d=o(1),\quad d^2+e=o(e_1),\quad e_1 r^2=o(1).              \tag{HT4}
\]
实际好盒要求全部内面满足 \(|1-U_p|\le e\)。从好盒到截面只用这个较小的阈值。以 G10 的 \(F=Q_1-Q_2\) 和左平凡化导数 \(B_U\) 计，在截面上取
\[
   \|a\|_\infty<d,\qquad \|F(U^0)+B_0a\|_\infty<e_1.           \tag{HT5}
\]
因此截面内 \(\|F(U(a))\|_\infty\le 2e_1\)，而实际好场有严格内区代表。直接要求 \(d^2=o(e)\) 在这里会失败。

### 2.1　可用的小图和谱界

逐项核对 G9–20 的变更。

* 每个长轴按长 \(\asymp r\) 的区间带固定比例交叠覆盖。周期小于 \(8r\) 的轴用四只交叠开弧，各弧和相邻点都在一个提升区间内。四轴取积，单图各边长 \(O(r)\)，帽权差 \(O(1/n)\)，图数 \(O(m/v(r))\)，交片与邻图数均有界。各图做坐标树规，逐根边扫 \(O(r)\) 个小面，边偏差 \(O(re)\)。交片上的过渡群元从一点给到 \(e\) 精度，逐边传播误差 \(O(r^2e)\)。各交片给一个网值，取每一非空表的实际好场作中心，共至多 \(\exp(Cq\log\beta)\) 份。同表两场的局部点变换在交叠上相差 \(O(r^2e)\)，四元数帽权平均再单位化时，权差的和为零，逐边误差至多 \(C(re+r^2e/n)\le d_0\)。短轴每只弧取自己的提升，交片按连通分量记录，未将任一环规成一。
* 对点阵 \(\Delta_U=D_U^*D_U\) 和 G11 的各边方向块 \(\mathcal A_U\)，\(I-A/16\) 的幂受标量懒游走支配。周期轴用 Fourier，开轴用余弦或本向 Dirichlet。至 \(r^2\) 步的对角界为 \(C/v(\sqrt j)\)，更长取 \(C/v(r)\)。所以低于固定倍 \(\tau^2\) 的根有 \(O(q)\) 个。\((A+\tau^2)^{-1}\) 对角为 \(O(1)\)，平方逆的对角为 \(O(J)\)。确实，在 \(u\le c_0\beta^{1/12}\) 时按四维求和，其后 \(v(u)\ge c u\beta^{1/4}\)，一阶逆的后段至多 \(C r/\beta^{1/4}\)。平方逆按二进尺度求和，每段至多 \(C u^4/v(u)\le C r^4/v(r)\)。由 G11 的局部恒等式和 \(e_1 r^2=o(1)\)，\(G_U+\tau^2\asymp\mathcal A_U+\tau^2\)，其中 \(G_U=B_U^*B_U+D_U D_U^*\)。平方逆只需其迹上端 \(CmJ\)，低根计数和一阶逆的对角界照用。
* G15 的 \(\mathcal L_U=\chi(\Delta_U/\tau^2)\Delta_U^+D_U^*\) 保持 \(\|\mathcal L_U\|_{\infty\to\infty}\le C b^3r\)、\(\|D_U\mathcal L_U\|_{\infty\to\infty}\le Cb^3\)。对每个尺度 \(u\le r\) 用开轴偶反射、周期轴向通用覆盖格提升，在半径 \(3u+10\) 上用坐标规。逐边偏差 \(O(ue_1)\)，G16 的局部标量差分估计只吸收 \(C u^2 e_1=o(1)\)，即使提升重复同一原面也成立。低点谱的梯度行二范为 \(O(\log(2+u)/(u\sqrt{v(u)}))\)。光滑乘子余弦级数截到次数 \(\lceil bu\rceil\) 时，原盒上行支撑至多 \(Cb^4v(u)\)。任意固定次幂的小尾可按 \(m\le(2L)^4\) 吸收。其余两项 \(\|\mathcal L_U\|_{2\to2}\le r\)、\(\operatorname{Tr}((\mathcal L_U^*\mathcal L_U)^2)\le CmJ\) 来自点谱。
* 对中心令 \(P\) 为点谱 \(\lambda\ge4\tau^2\) 的列基，\(H=D_0P(P^*\Delta_0P)^{-1/2}\)，\(\mathcal S=\ker H^*\)。从上面的半径 \(d_0\) 按 G §4.1 以 \(\mathcal L_{U^0}\) 收缩，收缩量 \(O(b^6 r d_0)\)，得到 \(a\in\mathcal S\)、\(\|a\|_\infty<d/4\)。由 \(d^2+e=o(e_1)\)，HT5 的另一约束也有内区余量。
* 用逐边指数的左平凡化导数 \(W\)，权 \(w(a)=\det W(a)|\det H^*W(a)^{-1}D_{U(a)}P|\)。G18 第一行、H7 的有限维换元给每份覆盖的上端 \(e^{Cq\log\beta}(2\pi^2)^{m-E_Q}\int_{\mathcal S\cap\mathrm{HT5}}\Phi(U(a))w(a)\,da\)。只需高点横截的最小奇异值 \(\ge\tau\)、低点维数 \(O(q)\) 和上面的内区余量。平坦全一中心的下端用 \(e^{-Cq\log\beta}\) 和 \(\|a\|_\infty<\alpha=\beta^{-1/2}\log\beta\)。按四轴间距 \(r\) 取网点，短周期只需一张片，网点总数 \(O(m/v(r))\)。任一点距网点 \(O(r)\)，故同网值的规变左商为 \(\exp\psi\)，\(\|\psi\|_\infty=O(r\alpha)\)、\(\|D_0\psi\|_\infty=O(\alpha)\)。G19 的单射和低维 Schur 补界在此凸交上逐边相同。上端只用于有内区代表的实际好场，下端只用于平坦小图。

### 2.2　高频积分保留的误差

写 \(\ell(A)=\operatorname{Tr}\log\max(A,\tau^2 I)\)。用 G20 的分解 \(a=a_{\rm lo}+Tz\)，\(T\) 为 \(B_0|_{\mathcal S}\) 右奇异值至少 \(2\tau\) 的列基，列数 \(l=3(E_Q-m)+O(q)\)，其余维数 \(O(q)\)。固定低坐标，在整个 HT5 凸截面用无源高频权 \(p\propto w\exp(-\beta\|F\|^2/2)\)，令 \(a_*=E_p a\)，星号指这个场处的量。所需 G21 的形式为
\[
 \log\int w(a)e^{-\beta\|F\|^2/2}\,dz
 \le \tfrac l2\log(2\pi/\beta)-\ell(\Delta_*)
        +C\{q\log\beta + m e_1^2J + m J^2/\beta\}.             \tag{HT6}
\]
下面说明 G21–29 哪些界随 \(J\) 改变。[固定面投影的另一证明](Direct.md) 改用 H15 的两组列，可以省去 G24–28 和 \(J^2/\beta\) 比较。

1. 令 \(A=B_0T\)。由 G20 的变分证明，
\(T(A^*A)^{-1}T^*\preceq C(\mathcal A_0+\tau^2)^{-1}\)。G22 使用一阶逆对角得到 \(|\partial_v^2\log w|\le C\|v\|^2\)。作用 Hessian 中的 Gram 部分由 \(d r=o(1)\) 比较，余项的范数为 \(O(e_1)\)，故 G23 在此凸域给 \(\operatorname{Cov}_p z\preceq C\beta^{-1}(A^*A)^{-1}\)。
2. 置 \(Q_1=\mathcal L_* W_*T\)、\(h=Q_1(z-E_pz)\)，将 \(F\) 在各面首尾按 \(\exp(-h)\) 作点规变，再正交投到 \(B_*(I-D_*\mathcal L_*)W_*T\) 的像，得方维读数 \(Y\)。其导数 \(K_z\) 在均值处的奇异值与 \(A\) 二次型可比。相对于均值处导数，全域变化的范数为 \(O(dr+e_1r^2+b^3rd)=o(1)\)，由 \(\|B_*D_*\|=O(e_1)\) 及逐面微分，故单射。保持
\[
 E_p(\|z-E_pz\|^2+\|h\|^2)\le C m J/\beta .
\]
这里 \(h\) 的二矩用 \(\operatorname{Tr}(Q_1^*Q_1)^2\) 与 \(\operatorname{Tr}(A^*A)^{-2}\) 的 Hilbert–Schmidt 配对，两项均至多 \(C m J\)，幂在取迹之前。
3. \(TK_z^{-1}\) 每行二范为 \(O(1)\)，\(Q_1K_z^{-1}\) 每行为 \(O(\sqrt J)\)。后一式用 \(G_*\succeq D_*D_*^*\)，把 \(\mathcal L_*(G_*+\tau^2)^{-1}\mathcal L_*^*\) 上控到 \(C(\Delta_*+\tau^2)^{-2}\)，\(W_*-I\) 的误差按 \(d^2r^2\) 处理。G26 的逐行导数界为 \(CJ(\|Tv\|^2+\|Q_1v\|^2)\)。故在均值处 Taylor 后，\(E_p\log(|\det K_z|/w(a))\) 与均值处之差的绝对值至多 \(CmJ^2/\beta\)。这一步全程保留两个 \(J\)。
4. G29 的均值处体积下端为
\[
 \log(|\det K_*|/w(a_*))\ge
      \tfrac12\ell(G_*)-\ell(\Delta_*)-C(q\log\beta + m e_1^2J)
 \ge \ell(\Delta_*)-C(q\log\beta + m e_1^2J).
\]
第一式以 \(C_P=P^*\Delta_*P\) 归一高点列，非零的 \(B_*D_*\) 项付 \(C e_1^2\operatorname{Tr} C_P^{-2}\le C m e_1^2 J\)，由最小奇异值和交错。压缩到 [G29](../physical-gauge143/README.md) 的两组列时只需 \(\tau-Ce_1r\ge c\tau\)，被删维数 \(O(q)\)。第二式用 G14，抬低根后异向扰动的一次迹严格为零，余项按平方逆迹付 \(C m e_1^2J\)。补开轴周期只改 \(O(m/L)\) 秩，四向块仍分别为点阵与其酉共轭的平均。
5. 单射、\(\|Y\|\le\|F\|\) 与 Jensen 给
\[
 \left(\int we^{-\beta\|F\|^2/2}\,dz\right)
          \exp E_p\log(|\det K_z|/w)\le (2\pi/\beta)^{l/2},
\]
即 HT6。低坐标体积和图数各付 \(O(q\log\beta)\) 的对数费用。

全一平坦中心的无源下端用 G32–33，\(B_0D_0=0\) 给高频体积比，低坐标取二范 \(\le\beta^{-40}\)，高坐标高斯在 \(\|Tz\|_\infty<\alpha/2\) 内的质量至少一半，由一阶逆对角界和 \(m\) 为多项式。将 \(a,-a\) 配对，费用至多 \(Cm(\alpha^2+\beta\alpha^4)\)。记 \(\Delta_{1,Q}\) 为同盒全一联络点阵，得到
\[
 \log Z_{Q,0}\ge m p_{\rm H}-\ell(\Delta_{1,Q})
                  -C m\log\beta/v(r),\qquad
 p_{\rm H}=3\log\!\left(\frac{(2\pi/\beta)^{3/2}}{2\pi^2}\right).
                                                                    \tag{HT7}
\]
因 \(v(r)\le r^4\)，上面的配对误差已被吸收。后面直接与这份相同几何的截断行列式比较，所有短周期贡献都留在共同项里。

## 3　固定扩散距离的多个绕数

若 \(U\) 在盒内满足 \(\|F\|_\infty\le 2e_1\)，则
\[
 \ell(\Delta_U)-\ell(\Delta_{1,Q})
   \ge \frac{c}{v(s)}\sum_{x\in Q}
              1_{\{\sin\phi_x(U)\ge 4M/s\}}
     -C m\left(\frac1{v(r)}+\frac{s^2}{L v(s)}\right).           \tag{HT8}
\]
这里按四维顶点计，沿 \(M\) 轴平移一根列只改变共轭。证明只取正的迹差，无需外壁外推或无限体积极限。

按 G31，在开盒点阵直接展开
\[
 \ell(\Delta_U)=3m\log16-
      \sum_{j=1}^{r^2}\frac{\operatorname{Tr}(I-\Delta_U/16)^j}{j}
        +O(m/v(r)).
\]
小于 \(\tau^2\) 的每根误差有界，其他根的尾之和用半长懒游走的迹界。自由端点少去的邻步停在原地，矩阵停步为标量乘一。两份有限和相减，每条回路的贡献为非负的 \(3-\operatorname{tr}\operatorname{Ad}U_{\rm loop}\)。只选离开壁至少 \(2s^2+2\) 的起点和 \(s^2\le j\le2s^2\)。余下的起点至多 \(Cm s^2/L\) 个。

给覆盖格的终点取
\[
  w=(pM,kA,lB,0),\quad
  |p|\le P=\lfloor s/M\rfloor,\quad |k|\le\lfloor s/A\rfloor,
                 \quad |l|\le\lfloor s/B\rfloor.
\]
每个终点的无条件概率至少 \(c s^{-4}\)。每步先均匀取一轴，再以 \((1/4,1/2,1/4)\) 走负、停、正。以有固定下端的概率，各轴分得步数 \(m_i\in[j/8,j/2]\)，给定这四个数，各轴终值为独立的 \({\rm Bin}(2m_i,1/2)-m_i\)。Stirling 或相邻项连乘给每个要求的点质量至少 \(c/s\)。

条件于终点，将路径按固定轴序化为坐标路。所需基本面张数的条件均值至多 \(C(j\log(2+j)+|w|^2)\)。确实给终点后增量可交换，任意长 \(a\) 的子段位移二矩至多 \(Ca+(a/j)^2|w|^2\)，可先给所有步种类的计数后作无放回抽样。递归二分整路，合并两条坐标子路时异轴交换次数至多两子段位移二次和的常数倍，按层求和即得。每次交换使群积改变至多 \(2e_1\)。故每个终点的条件伴随迹与
\[
              \operatorname{tr}(R_x^p S_{kl}),\qquad
 R_x=\operatorname{Ad}H_x,\quad
 S_{kl}=\operatorname{Ad}(H_{A,x}^k H_{B,x}^l)
\]
相差至多 \(C e_1 s^2\log(2+s)=o(1)\)。零绕轴的因子直接取一，开轴不读圈。每个坐标段终点在原格上都回到 \(x\)，所以 \(S_{kl}\) 与 \(p\) 无关。没有要求三个圈可交换。

在 \(\sin\phi_x\ge4M/s\) 时，对任一正交矩阵 \(S_{kl}\)，沿 \(R_x\) 的轴与旋转平面分解，
\[
 \frac1{2P+1}\sum_{p=-P}^P \operatorname{tr}(R_x^p S_{kl})
 \le 1+\frac{2}{(2P+1)|\sin\phi_x|}\le\frac32 .
\]
用的是 \(\left|\sum_{p=-P}^{P}e^{2ip\phi}\right|\le1/|\sin\phi|\)。故在固定 \(k,l\) 下，条件迹差的和至少 \(c(2P+1)\)。先利用**每一项非负**把不同终点概率下换为共同下端 \(c s^{-4}\)，再求这个无权和，避免错误假设各绕数等概率。终点总数 \(\asymp s^4/v(s)\)，而 \(\sum_{j=s^2}^{2s^2}1/j\asymp1\)。得到 HT8。

## 4　带源及单点尾

### 4.1　原场中大量偏角的代价

记全圆顶点数 \(V\)，
\[
 Y(U)=\sum_{x\in\Lambda} 1_{\{\sin\phi_x(U)\ge8M/s\}}.
\]
存在固定小常数 \(a_0>0\) 使
\[
      \log E\exp\{a_0Y/v(s)\}\le C V\log\beta/v(r).               \tag{HT9}
\]
也可把单列指标替换为固定光滑截断 \(0\le h(s\sin\phi/M)\le1\)，其中 \(h\) 在 \([0,8]\) 为零、在 \([9,\infty)\) 为一。此时下文涉及指标的阈值从 8 改成 9 即可。以下使用指标，G8 和 H7 的可测权版本已经足够。

对带源全圆，任一面可选所含的一条非 \(M\) 轴作转移方向。源沿此轴为片上同一正乘子，包含完整 \(M\) 轴绕圈。由 G8 的电核比较，任一面违反 \(e\) 的概率至多 \(C\exp(-c b^2)\)，没有要求源的 Fourier 系数有符号。每盒体积至多多项式，故按体积加权的坏盒占比，以至少一半带源质量小于 \(\exp(-c' b^2)\)。只估这一半即可。

删跨盒面取上端，按所有坏盒名单求和，名单对数数目 \(O(1+V/L)\)。坏盒用全 Haar 和源上确界，与 HT7 的差至多每顶点 \(C\log\beta\)。每只好盒先用 HT5 的换元。在同一低坐标截面中，每根实际列与无源均值场的 \(\sin\phi\) 相差至多 \(CMd=o(M/s)\)，由弦距的乘积望远镜和 \(sd=o(1)\)。所以本盒源在整个截面上的上确界可用
\[
       \frac{a_0}{v(s)} \sum_{x\in Q}1_{\{\sin\phi_x(U_*)\ge4M/s\}}
\]
控制。由 HT6、HT8 取 \(a_0\) 小于 HT8 的常数，完全由行列式的损失支付。图数、低维体积及 HT3 给好盒带源积分上端
\[
         m p_{\rm H}-\ell(\Delta_{1,Q})+
          C m\left(\frac{\log\beta}{v(r)}+\frac{s^2}{L v(s)}\right)
\]
（对数计）。无源分母用 HT7，所有跨盒边用全 Haar，跨盒面每张另付 \(2\beta\)。因 \(v(r)/v(s)\le (r/s)^4\)、\(v(r)\le r^4\)、\(V\ge v(r)\)，边界、名单、坏盒及半质量所付常数都可吸收，即得 HT9。特别，对于任一固定 \(a>0\)，
\[
                P\{Y\ge aV\}\le\exp[-c_aV/v(s)].              \tag{HT10}
\]
用到了 \(v(r)/v(s)\ge r/s\gtrsim\beta^{1/200}\)，此处只需一条长轴。

### 4.2　直接在原周期上扩张一次事件

在除 \(M\) 外的每一轴 \(i\) 长度记为 \(N_i\)。若 \(N_i<4D\)，取整根轴。其余轴取长 \(D\) 的闭区间。用它们的积和整条 \(M\) 轴组成含 \(x\) 的块 \(B_0\)，顶点数 \(O(MD^3)\)。定义事件
\[
             \mathcal E=\{\forall y\in B_0,\ \sin\phi_y\ge 8M/s\}.
\]
若 \(\sin\phi_x>16M/s\)，且整块内每张面均不超过 \(e\)，则 \(\mathcal E\) 成立。沿其余三轴至任意列只需 \(O(D)\) 步，每步以整条 \(M\) 面带比较，共轭不改变特征角，故振幅 \(O(DMe)=o(M/s)\)。由 G8 在无源圆上对本块求并，
\[
         P\{\sin\phi_x>16M/s\}\le P(\mathcal E)+C e^{-c b^2}.   \tag{HT11}
\]

对每条 \(N_i\ge4D\) 的轴取
\[
      K_i=2^{\lfloor\log_2(N_i/(2D))\rfloor},\qquad
                       N_i/4<K_iD\le N_i/2.
\]
其余轴置 \(K_i=1\)。按 [DA53](../physical-audit149/README.md) 各轴仅插入一带，\(P(\mathcal E)\le P(\mathcal E_{\rm tiled})^{1/K}\)，\(K=\prod_i K_i\)。说明该步在非整除时为何仍用同一分母。沿一轴令 \(T\succeq0\) 为原普通一步转移，\(A\) 为含事件的闭带核，两端片的磁权各半。记轴长 \(R\)、\(k=K_i\ge2\)、\(w=R/k-D\)。Schatten Hölder 给
\[
 \frac{|\operatorname{Tr}A T^{R-D}|}{\operatorname{Tr} T^R}
 \le \left(\frac{\|AT^w\|_k^k}{\operatorname{Tr}T^R}\right)^{1/k},
 \qquad
 \|AT^w\|_k^k=\operatorname{Tr}\left[((A^*A)T^{2w})^{k/2}\right]
       \le\operatorname{Tr}\left[(A^*A)^{k/2}T^{R-kD}\right].
\]
最后一步对正 \(X,Y\) 用 \(|\operatorname{Tr}[(XY)^p]|\le\|XY\|_p^p=\operatorname{Tr}[(X^2Y^2)^{p/2}]\) 逐次二分偶指数。最右侧是原周期内一带交替镜像复制 \(k\) 次的积分，余步数为整数。这里只读整列角的指标，镜像不改变阈值。沿其余轴重复时已经展开的事件仍局限于当前的一条闭带。于是 \(\mathcal E_{\rm tiled}\) 要求至少 \(4^{-3}\) 比例的顶点都过阈值，含公共端点时只计其并集。

由 HT10，
\[
 P(\mathcal E)\le \exp[-c V/(K v(s))]
                   \le \exp[-c' v(D)/v(s)]
                   \le \exp[-c'' D/s].
\]
最后用 \(N\ge c_0\beta^2\) 和 \(M<s\)。合并 HT11 得 HT1，继而 HT2。整个扩张只使用原无源普通圆。逐轴换成新周长的配分比可能重复放大沿未展开轴的误差，DA53 回避了这一步。

## 5　交接边界、反查及复算

* 与 #305 的衔接为确定位置的 HT2。任意固定阶矩或多项式多处事先指定的列也可用 HT1 求并。对偏角只给普通周期原律的上端，不给任意钉场条件律的同一上端。将薄横周期的余项按原格重复展开时，仍须核对具体形变所需的搬运和系数。这里没有改动 #305 或声称其余证明步骤已完成。
* 单轴中心缝翻号使 \(H_x\mapsto-H_x\) 并保持原律，故不能换成 \(\|H_x-1\|_2\to0\)。若只保留 \((pM,0,0,0)\) 一类终点，单点费用为 \(1/(Ms^3)\)，在 \(A=B=M\ll s\) 时少了 \((s/M)^2\) 倍。若只取固定绕数 \(p\ge2\)，角 \(\pi/p\) 可令该项的伴随损失为零。多绕数求和和先取非负项下界均有实质作用。
* 薄圆部分最敏感的三处是 HT3 的两个 \(J\)，HT5 对实际小面和图内小面取不同阈值，以及 HT8 中固定 \(k,l\) 后仍须保留整段正负 \(p\)。没有使用任意裸参数平均或假定一个空间方向的无限体积极限。
* 本目录运行 `python3 -IB angles.py`，只读 Python 标准库，核算有理幂、绕数迹界、有限懒游走端点和非整除复制比例。该脚本不检验连续 Wilson 积分和大格极限。解析依赖与改动见 §§2–4。
