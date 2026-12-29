# 第 130 轮　冷圆的平方根尺度、单片判别和换号过程

研究与 [CP2、CP37–51](../physical-compression129/README.md) 相同的普通原场和发散平台列。所有结论以该页的原格和谱输入为前提。假设 \(Z_T=O(h)\)，令 \(L=\log(h/T^2)\to\infty\)。

* 在 \(T=o(\sqrt h)\) 的整个范围，CP41 只需 \(s/T\le1/4,\ (s/T)L\to\infty\)。在有正比例额外热权时，在非平台分支上，窗口内**坏号段数与内部换号接点数之和**小于 \(b_0(s/T)L\) 的概率至多 \(C\exp[-(s/T)L/4]\)，见 CL6、CL10。CL10b–d 另用两张片直接判别，允许保留比例趋一。在非平台分支上，两条弧的对数核比同时有下端。
* 仅使用普通圆时，CL20a 直接把整带判别换成 \(T-t\) 圆的单片律乘 \(Z_{T-t}/Z_T\)，不限制 \(T\) 的上端。在真首根态或真冷圆非平台分支上，完整保留带与普通平台的共同质量等于 \(\int\min(\pi,q_t)+o(1)\)。\(\pi\) 是普通单片密度，\(q_t\) 把各高根的单片热权乘 \(e^{-t\lambda_i}\)。在固定正时长，整带能以消失错率分开两源，当且仅当**单片**已经能。这仍允许两份单片同律而两片有固定判别优势。CL19–24 给出任意固定赔率、可逆的概率模拟及只需两张端片的验收。
* 若单片上存在正量共同部分，且首指数有正下端，则给出完整起始片，仍须为换号后的片号提供对数量级的条件熵。CL26–27 允许 \(ct=O(1)\) 的时间尺度，名单上限为 \(o(h/t^2)\)。这里不要求整份高态单片律都避开普通稀有集。
* 若高态在普通单片稀有集上的质量也消失，则在 \(1/c\) 时间单位的有限网格上，换号过程服从 CL30 的混合律。先固定一条根，整段都用同一速率。固定物理时距上还有 CL35 的整片 Markov 近似，按**联合总变差**计。多谱带经过中间观测时保留所有交叉项。
* 给出两端及整条补弧的全部原边，猜中间一张片。CL35a 仍不需 CL23。在中间片落于普通可见区且不同于两个端号时，固定正时距下任何 \(o(h)\) 名单的命中子概率趋零。若另有 CL23，CL35b 给条件熵的首项。
* §9 给正半群对照。平方根边界、固定时长与单片的差别、不同速率的相关性以及短名单尺度都能用有限矩阵检验。反向对照只检验时间核推理。

## 1　实际时长和上游输入

沿用四维基本表示 \(SU(2)\)、同一普通 Wilson 历史、完整 Gauss 空间、共同四体积减法、真实格平移与换轴、[普通 S1 全尾](../physical-spectra116/RECORDS.md) 及指定相接口。长度按 \(u_n=2^n u_0\) 计，三条空间边在固定正紧窗。\(h=h_n\to\infty\) 用 CP2 的单位，只在同一空间截面改变第四轴的长度。每层先安排有限物理前缀内全部倍数、分点、时长、片与检验，选共同格距及相容的整数步，沿原历史加细、扩外盒，最后沿物理层取列。允许在有余量处作相容的整步逼近。所有辅助小正时长先固定，送零在上述先后限之后。取有限多个观察时刻后才可令其个数增加。标签、测试、谱基、辅助随机核可依实际格选择。结论按该顺序读上端，对相容聚点成立。若谱根恰在所用门槛，按有限格同一份分组作全部运算，无须识别不同格的向量。

记 \(W_t\) 为原普通转移核，真实格步上为自伴正半定半群。有限原格上的 Wilson 权和共同减法给出的标量因子都严格正。给定两端后积分其余原边，故每个实际正时长都有 \(W_t(x,y)>0\)。下文的核比及条件桥 \(W_t(d\omega\mid x,y)\) 均在此格上取，桥的归一分母为 \(W_t(x,y)\)。两端底测度为整片积 Haar，记 \(dx\)。\(W_t(d\omega)\) 表示含两端和**全部**中间原边的带积分，端片磁面各收半权。拼接处仅积分一次。记 \(x,y\) 为首、末片，\(Z_t=\operatorname{Tr}W_t\)，在 \(D>t\) 圆上
\[
       Z_D\rho_D^t(d\omega)=W_t(d\omega)\,W_{D-t}(y,x).
\]
零宽时单片密度记 \(\pi_D(x)=W_D(x,x)/Z_D\)。密度乘默认底测度。一范对测度取全变差范数，对算子取迹范数，概率间 TV 为一范差的一半。选实正交本征基 \(\psi_i\)，热根为 \(e^{t\lambda_i}\)，\(c=\max_i\lambda_i\)。正时零谱在谱和内略去。CP2 在任意固定正紧窗给出
\[
  |Z_v-h|+\|W_v\|_{\rm op}+
      \sum_i\lambda_i^2e^{v\lambda_i}\le C,\qquad c\le C .
                                                               \tag{CL1}
\]
上端不统一到 \(v=0\)。所有谱插值仅用于迹和范数。逐点核比较和桥均用真实原格步。记 \(H=C(1+\log h)^C\)，可为固定几何放大常数。

## 2　固定短圆的号和整圈平台

### 2.1　对最大绝对本征值求一范

取固定 \(r>0\)，或在 CP42 允许的统一正紧窗选 \(r\)。在 \(4r\) 圆用 CP42 的对称端片号 \(a\)，\(m=h+O(1)\) 个字母。两片距 \(r\)，\(p_j\) 为该号概率。写
\[
 W=W_r,\quad H_j(x,y)=W(x,y)1_{\{a(x,y)=j\}},\quad
 w_j=\|H_j\|_{\rm HS}^2,\quad q_j=\operatorname{Tr}H_j^4,\quad
 v_j=Z_{4r}p_j,\quad \sigma_j=\|H_j\|_{\rm op}.
\]
各 \(H_j\) 是实对称逐点非负核，可以有负本征值。由 CP42 及其所用的 [L15](../physical-long120/README.md)，
\[
 \max_j w_j\le C,\quad
 \sum_j\big[(w_j-1)^2+(w_j^2-q_j)\big]\le H,\quad
 0\le v_j-q_j,\quad \sum_j(v_j-q_j)\le H.
\]
末两项由 \(4r\) 圆四段全同事件包含于首段报该号、且任意两次错配概率至多 \(H/h\) 得到。另有
\(\sum_j(v_j-w_j)^2\le(\max_jw_j)\|W_{3r}-W_r\|_{\rm HS}^2\le C\)，因为标签把端点对分成不交块。逐项使用恒等式
\[
 w_j-1=(v_j-w_j)+(w_j^2-q_j)-(v_j-q_j)-(w_j-1)^2 .
\]
只对第一项用 Cauchy，其余三项各付一范 \(O(H)\)。又在 \(w_j\ge1/2\) 上，
\(0\le w_j-\sigma_j^2\le(w_j^2-q_j)/w_j\)，其余只有 \(O(H)\) 个。故
\[
 \boxed{\quad
    \sum_j\big(|w_j-1|+|\sigma_j-1|\big)\le C\sqrt h,\qquad
    \sum_j(w_j-\sigma_j^2)\le C H .
       \quad}                                                    \tag{CL2}
\]
这里用 \(H=o(\sqrt h)\)。直接对 CP42 的平方和开根会在第一式多出随层增长的因子。

### 2.2　同一组号可用于所有更短窗口

给定整数 \(b\ge2\)，选 \(I_b=\{j:|\sigma_j-1|\le 1/b\}\)。至多删 \(Cb\sqrt h\) 个。对 \(2\le k\le b\)，令 \(\mathcal E_k^{(b)}\) 为连续 \(k\) 段全同且号在 \(I_b\)，带核 \(G_k^{(b)}=\sum_{j\in I_b} H_j^k\)。则
\[
 \boxed{\begin{aligned}
 &G_k^{(b)}\ge0\ \text{逐点},\quad
 G_k^{(b)}\preceq e\sum_{j\in I_b}H_j^2,\quad
       \|G_k^{(b)}\|_{\rm op}\le C_0,\\
 &Z_{2kr}\rho_{2kr}^{kr}(\mathcal E_k^{(b)})
       \ \ge\ \sum_{j\in I_b}\operatorname{Tr} H_j^{2k}
       \ \ge\ h-C(1+b\sqrt h),\\
 &\left|\sum_{j\in I_b}\operatorname{Tr}H_j^b-h\right|
       \le C(1+b\sqrt h).
 \end{aligned}}                                                  \tag{CL3}
\]
第一行先逐根用 \(z^k\le e z^2\) 于 \(|z|\le1+1/b\)，再对非负试向量用逐点 \(\sum H_j^2\le W_{2r}\)。逐点非负对称核可将试向量换为绝对值取算子范数。第二行只留整圈同一好号，且 \(\sigma^{2k}\ge1-2k|\sigma-1|\)。最后一行还适用于奇数 \(b\)。每个保留号可取一条正本征值 \(\sigma_j\)，由紧性和同样的绝对值比较。其余根的 \(b\) 次幂绝对和至多 \(e(w_j-\sigma_j^2)\)。主值用 \(|\sigma_j^b-1|\le e b|\sigma_j-1|\)。以上界对任意号是否相邻冲突都不作独立假定。

## 3　平方根尺度和同时窗口

设 \(T\to\infty,\ Z_T\le C h,\ L=\log(h/T^2)\to\infty\)。由固定两节点的凸割线 \(Z_T\ge h-C(1+T)\)，故 \(Z_T\asymp h\)。置 \(A=\{\lambda_i\ge1/T\}\)，则
\[
 \begin{split}
   |A|&\le C T^2,\qquad
     \sum_{i\in A}e^{v\lambda_i}
        \le (C T^2)^{1-v/T}Z_T^{v/T}\quad(0\le v\le T),\\
   \sum_{i\notin A}|e^{v\lambda_i}-e^{w\lambda_i}|
         &\le C T\sqrt h\qquad (r\le v,w\le T).
 \end{split}                                                     \tag{CL4}
\]
首式用 CL1 后用 Hölder。第二式中逐项以 \(eT|\lambda_i|e^{r\lambda_i}\) 上控，再用 CL1 和 Cauchy。下端 \(r\) 可换成任何固定正数。特别 \(r\le v\le T/2\) 时 \(|Z_v-h|\le C(1+T\sqrt h)\)。

令 \(s=kr,\ 2\le k\le b,\ \nu=s/T\le1/4,\ D=2s\)。在 \(\mathcal E=\mathcal E_k^{(b)}\) 上插入任意 \(|f|\le1\) 的带内读数，所得核逐点绝对值由 \(G_k^{(b)}\) 支配。故算子范数至多 \(C_0\)，补弧差只付
\[
 \begin{split}
 \frac{\|(Z_T\rho_T^s-Z_D\rho_D^s)|_{\mathcal E}\|_1}{Z_T}
   &\le C\frac{\|W_{T-s}-W_s\|_1}{Z_T}\\
   &\le C\big(e^{-L/2}+e^{-\nu L}\big).
 \end{split}                                                     \tag{CL5}
\]
末步用 CL4。再计 CL3 的短圆失重，得
\[
 \boxed{\begin{aligned}
 |Z_D-h|/h&\le C e^{-L/2},\\
 \rho_D^s(\mathcal E^c)+
 \left\|\rho_T^s|_{\mathcal E}-(h/Z_T)\rho_D^s\right\|_1
    &\le C\big(b/\sqrt h+e^{-L/2}+e^{-\nu L}\big),\\
 {\rm TV}(\rho_T^s,\rho_D^s)
    &=1-h/Z_T+O\big(b/\sqrt h+e^{-L/2}+e^{-\nu L}\big).
 \end{aligned}}                                                  \tag{CL6}
\]
末行下端用 \(\mathcal E\)，上端用该事件内的共同质量，\(h/Z_T\) 超过一的部分至多 \(O((1+T)/h)\)。取 \(b=k\)，只需 \(\nu L\to\infty\) 即得 CP41。带内保留全部原边，验收只用 \(k+1\) 张片。

现在取 \(T=Nr\)，均用 \(I_N\)。整圈全报同一好号记作 \(\mathcal P\)。对任一预定网格起点，CL3、CL6 给
\[
 \boxed{\quad
 |Z_T\Pr_T(\mathcal P)-h|\le C T\sqrt h,\qquad
 \Pr_T(\mathcal E_k^{(N)}\setminus\mathcal P)
    \le C(e^{-L/2}+e^{-(k/N)L})\quad(2\le k\le N/4).
 \quad}                                                         \tag{CL7}
\]
不必要求 \(N\) 偶。令 \(k_*=\max(6,\lceil K N\log L/L\rceil)\)，\(K>12\)。沿圈取长 \(\lfloor k_*/3\rfloor\) 的相邻整块，尾下不足一块可以留空。每个长 \(k_*\) 的循环窗口包含一整块，块长至少 \(k_*/6\)。CL7 对 \(O(1+N/k_*)\) 块求并即知，\(\mathcal P^c\) 与「存在一个连续 \(k_*\) 段全报同一好号的窗口」同时发生的概率为 \(o(1)\)。只对同一网格作同时断言。

### 3.1　坏块的精确展开

另设 \(Z_T\ge(1+\delta)h,\ \delta>0\)。由 CL4，\(A\) 上热权至少 \(\delta h/2\)，故 \(cT\ge L-O_\delta(1)\)，\(N\ge c_1 L\)。取预定的 \(k\) 段窗口 \(U\)，\(\nu=k/N\le1/4\)。\(M(U)\) 计报坏号的段数，加相邻两段报不同号的内部接点数。仅需处理 \(\nu L\) 大于固定常数的情形。

选 \(0<p\le1/8\)，\(d<c_1/4\) 足够小，令 \(q=\lfloor d\nu L\rfloor\)。分成 \(q\) 个块，长度相差至多一，各至少两段。块内全同好号的核记 \(B_j\)，自由核为 \(W_{\ell_j}\)，\(\ell_j\) 是块的物理长度。若 \(M(U)\le pq\)，则内部未通过的块至多 \(pq\) 个。以 \(\mathcal B\) 记后一个较大事件。各块之间的接点不检验。按**实际**未通过的块集 \(F\) 作互斥分解，
\[
 G_{\mathcal B}=
   \sum_{|F|\le pq}\prod_{j=1}^q
     \begin{cases}
       W_{\ell_j}-B_j,&j\in F,\\
       B_j,&j\notin F .
     \end{cases}                                                 \tag{CL8}
\]
乘积按时间顺序。可共享片，不重复使用时间步。展开至多 \(\sum_{l\le pq}\binom ql2^l\le3^q\) 个有号乘积。每项的自由弧总长 \(u\le2p\nu T\)。用原事件可得 \(\operatorname{Tr}G_{\mathcal B} W_s\le Z_{2s}\)。求与 \(D_*=W_{T-s}-W_s\) 的迹时再展开。这里不能先将少错事件逐点换成一堆较大的正核，再假定有符号差的迹或一般 Schatten 范数也单调。

### 3.2　把每条自由弧的指数按长度分配

写 \(\theta=u/T,\ z=(1-\theta)^{-1}\)，故 \(1\le z\le4/3\)。在 CL8 的每个乘积中对受限块用算子范数，对自由弧用 \(T/\ell_j\) 范数，恰有 \(\|W_{\ell_j}\|_{T/\ell_j}=Z_T^{\ell_j/T}\)。对 \(D_*\) 用 \(z\) 范数。设 \(D_A,D_{A^c}\) 为其两批谱项。由 \(z(T-s)\le T\) 及 CL4，
\[
 \begin{split}
 \|D_A\|_z&\le (C T^2)^{\nu-\theta} Z_T^{1-\nu},\\
 \|D_{A^c}\|_z
 &\le C T\left(\sum_i\lambda_i^2 e^{r\lambda_i}\right)^{1/2}
        \left(Z_{rz/(2-z)}\right)^{1/z-1/2}
 \le C T h^{1/z-1/2}.
 \end{split}                                                     \tag{CL9}
\]
第二行对 \(|\lambda_i|e^{r\lambda_i}\) 分出两个半指数，另一个时长在 \([r,2r]\)。Schatten Hölder 的倒指数之和为 \(\theta+1/z=1\)。乘 \(Z_T^{\theta-1}\) 后，两项分别至多 \(C e^{-(1-2p)\nu L},\ C e^{-L/2}\)。选 \(C_0\ge1\) 如 CL3，令 \(d\log(3C_0)\le1/4\)。合计得
\[
  \Pr_T(\mathcal B)\le Z_{2s}/Z_T+C e^{-\nu L/2}.
\]
因 \(\mathcal P\subset\mathcal B\)，减去 CL7，再用 \(\Pr_T(\mathcal P^c)\ge\delta/[2(1+\delta)]\) 及 \(q\ge d\nu L/2\)，得
\[
 \boxed{\qquad
 \Pr_T\{M(U)<b_0\nu L\mid \mathcal P^c\}
       \le C_\delta e^{-\nu L/4},\qquad b_0=pd/2 .
 \qquad}                                                         \tag{CL10}
\]
小 \(\nu L\) 由常数吸收。取充分大的固定 \(K_1\)，把整圈均分到块长约 \(K_1N\log L/(8L)\)，按 CL10 求并。以趋一的条件概率，每个长度至少 \(K_1N\log L/L\) 的循环窗口，同时有 \(M(U)\ge(b_0/2)(|U|/N)L\)。只数完全包含的块内部，所含总长至少窗口的一半。这也给整圈固定常数的下端。这里 \(M(U)\) 中的坏号段数不能省去。§9.1 给出非平台历史几乎总是整圈报同一个坏号的严格正核例子。

### 3.3　只读两张片，保留带可占去几乎整圈

以下判别无需先构造号。与 §2 的号比较时才取 \(T=Nr\)。仍假设 \(Z_T=O(h)\)，\(L=\log(h/T^2)\to\infty\)。取 \(t+g=T,\ t,g\ge r\)，保留长 \(t\) 的任意一段，令 \(D=t+r\)。对所见两片 \(x,y\) 置
\[
   R_a(x,y)=\frac{W_a(x,y)}{W_r(x,y)},\qquad
   V(a)=\frac{\|W_a-W_r\|_1}{h}
       \le C(e^{-L/2}+e^{-(1-a/T)L})\quad(r\le a\le T).
\]
末式用 CL4。一范为迹范数，核比在真实有限格上取。只需如下带绝对值的比较，
\[
 \int W_r(x,y)|W_a(x,y)-W_r(x,y)|\,dxdy\le
                         \|W_r\|_{\rm op}\, hV(a).
                                                                 \tag{CL10a}
\]
将差核按本征基展开，逐项以非负的 \(W_r\) 作用在 \(|\psi_i|\) 上即得。

用 \(E_g=\{R_g\le2\}\) 验收。两圆的真实补弧核分别是 \(W_g,W_r\)，有
\[
 \boxed{\begin{aligned}
 |Z_D-h|/h&\le C(V(t)+1/h),\\
 h^{-1}\big\|Z_T\rho_T^t|_{E_g}-Z_D\rho_D^t\big\|_1
     &\le C(V(t)+V(g)),\\
 {\rm TV}(\rho_T^t,\rho_D^t)&=1-h/Z_T+O(V(t)+V(g)+1/h).
 \end{aligned}}                                                 \tag{CL10b}
\]
首行由 \(Z_D=\operatorname{Tr}W_r W_t\)。第二行左边乘 \(h\) 即
\(\int W_t W_r|R_g1_{E_g}-1|\)，核逐点相乘。最后的绝对值既至多一也至多 \(|R_g-1|\)。将 \(W_t\) 换成 \(W_r\) 再用两次 CL10a 即得。特别 \(\rho_D^t(E_g^c)\) 也受同阶上控。取共同质量和事件验收率即得第三行。

因此只要 \(\min(t,g)L/T\to\infty\)，两张完整原片就能达到这两份**整带**律的最优 TV 到 \(o(1)\)。例如 \(g/T\asymp L^{-1/2}\)，保留比例趋一。短圆此时选 \(t+r\)。若 \(t\le T/4\)，还可按 CL6 改用短圆 \(2t\)，误差同阶。确实 \(W_t^2,W_r^2\) 的逐点平方之差一范至多
\[
       |Z_{2t}-Z_{2r}|+4\int W_r|W_t-W_r|
\]
（先估 \(W_r^2-W_t^2\) 的正部），且 \(W_tW_r\) 到 \(W_r^2\) 用 CL10a。全部比较共用长 \(t\) 的真条件桥。

**同一场核验。** 若 \(T=Nr\)，上述起点甚至无须在网格上。对 \(B\ge2\) 令 \(E_g(B)=\{R_g\le B\}\)。在 \(\mathcal P\) 上，所保留的弧中，从第一个网格点到最后一个网格点的连续整段全同好号。这一内部条件单独给出的保留带核 \(G\) 算子范数至多 \(C\)，由 CL3，外侧两段不足一格网长，各付 \(e^{rc_+}\)，\(c_+=\max(c,0)\)。若不足两整段则 \(t\le3r\)，直接用 \(W_t\)。因 \(E_g(B)^c\) 上 \(W_g\le2|W_g-W_r|\)，用 CL10a 的证明把其中 \(W_r\) 权换成 \(G\)，得
\[
       \Pr_T(\mathcal P\cap E_g(B)^c)\le C V(g).
\]
结合 CL7、CL10b，
\[
       \boxed{\ \Pr_T(\mathcal P\triangle E_g)
               \le C(e^{-L/2}+e^{-tL/T}+e^{-gL/T}).\ }             \tag{CL10c}
\]
这比较两种**实际**验收事件，没有由两份验收率相近推出同场一致。

### 3.4　非平台时两条弧的核比同时有多大

令 \(L_*=L+2\log L\)。对 \(x_0\ge0,\ B=\exp[(g/T)L_*-x_0]\ge2\)，有
\[
 \boxed{\quad
 \Pr_T\{\mathcal P^c,\ \log R_g\le(g/T)L_*-x_0\}
      \le C(e^{-L/2}+e^{-tL/T}+e^{-x_0/2}).
 \quad}                                                         \tag{CL10d}
\]
同理交换 \(t,g\)。若两侧占比乘 \(L\) 都趋于无穷，且有 CL10 的 \(\delta\)，则在 \(\mathcal P^c\) 内，两条弧的对数核比分别至少为 \((t/T)L_*,(g/T)L_*\) 减去依概率有界的量。这一对片可预定在任意位置。

证明以 \(C_B=1_{E_g(B)}W_g\) 作逐点核。有
\(\|C_B\|_{\rm op}\le C B,\ 
 \|C_B\|_{\rm HS}^2\le B Z_{g+r}\le C B h\)，末步由凸性及 \(g+r\le T\)。把差 \(W_t-W_r\) 的谱分成
\(T\lambda_i\ge L/2\) 与余下两批。第一批至多 \(C T^2/L^2\) 条，故其迹范数至多
\(C h\exp[-(g/T)L_*]\)，用 CL4 相同的 Hölder。第二批的 HS 范数至多
\[
                       C\,\frac{T}{L}\exp[(t/T)L/2].
\]
确实对负根用 \(t|\lambda|e^{r\lambda}\)，对正根用
\((2T/L)\lambda(e^{(t/T)L/2}-1)\)，由指数割线单调。负根的因子也由右端吸收，因 \(z\le C e^{z/2}\) 于 \(z\ge0\)。两批分别配 \(C_B\) 的算子、HS 范数，得到
\[
 h^{-1}|\operatorname{Tr} C_B(W_t-W_r)|
 \le C\!\left(B e^{-(g/T)L_*}
       +\frac{\sqrt B}{L}\,e^{-(g/T)L/2}\right)
 \le C(e^{-x_0}+e^{-x_0/2}).
\]
另一方面 \(\operatorname{Tr} C_B W_r\le Z_{g+r}\le h+C(1+hV(g))\)。从这两项给出的 \(Z_T\Pr_T(E_g(B))\) 上端中扣掉 \(\mathcal P\cap E_g(B)\)，用 CL7 和 CL10c 前的估计，便得 CL10d。

## 4　用真正的条件历史比较谱态

仍在 CL7、CL10 的有正比例额外热权分支。记
\[
 H_T=\sum_{i\in A}e^{T\lambda_i},\qquad
 \beta_i=e^{T\lambda_i}/H_T\quad(i\in A).
\]
在下文也允许**单取真首根态**，这时 \(\beta\) 仅在正的首根本征函数上取一，\(c\ge0\)。单取时只需 CL1，不需有峰。共用记号
\[
 \begin{aligned}
 q(x)&=\sum_i\beta_i\psi_i(x)^2,\qquad
 q_t(x)=\sum_i\beta_i e^{-t\lambda_i}\psi_i(x)^2,\\
 dS_\beta^t(\omega)&=
       W_t(d\omega)\sum_i\beta_i e^{-t\lambda_i}\psi_i(x)\psi_i(y).
 \end{aligned}
\]
\(q=q_0\)，\(0\le q_t\le q\)。这里下标 \(t\) 是保留时长，区别于 §2 的标量 \(q_j\)。\(S_\beta^t\) 总质量一，单片边缘恰为 \(q\)，一般有符号。对热权选择，由 CL4、CL7，
\[
 \begin{split}
 Z_T&=h+H_T+O(T\sqrt h),\qquad H_T\asymp h,\qquad
     cT\ge L-O_\delta(1),\\
 T\sum_i\beta_i(c-\lambda_i)
     &=Tc-\log H_T-\sum_i\beta_i\log\beta_i
       \le\log(C T^2).
 \end{split}                                                     \tag{CL11}
\]
用了 \(H_T\ge e^{Tc}\)。特别平均缺口趋零，未必是 \(o(c)\)。

保留宽 \(t\ge t_0>0\) 的完整带，允许
\[
                  t=o(\sqrt h),\qquad ct=O(1).
\]
热权情形下 \(t/T=o(1)\)。令 \(Q^t\) 为原 \(T\) 圆给定 \(\mathcal P^c\) 后的带律，\(Q_{\rm pl}^t\) 为给定 \(\mathcal P\) 后的带律，\(P_t=\rho_{2t}^t\)。则
\[
 \boxed{\quad
 \|Q_{\rm pl}^t-P_t\|_1+\|Q^t-S_\beta^t\|_1=o(1),
       \qquad \|Q^0-q\,dx\|_1=o(1).
 \quad}                                                         \tag{CL12}
\]
单取首根时令 \(Q^t=S_\beta^t\)，它本来就是正的平稳首根过程，省去平台条件项。正性来自有限原格真首根向量可取非负。任意近顶单根或正权混合若 \(\sum\beta_i(c-\lambda_i)=o(1)\)、\(\lambda_i\ge0\)，也可在固定时长上取下面 CL13 的正概率近似。

**证明。** 先在网格上用 \(s_*=\lfloor N/4\rfloor r\) 的较宽窗口覆盖所见带，可从所见带左端之前最近一个网格点起步。CL6–7 给 \(\mathcal E^{(N)}_{s_*/r}\) 和 \(\mathcal P\) 所差质量 \(o(1)\)，故给 \(\mathcal P\) 后在宽窗口上距 \(\rho_{2s_*}^{s_*}\) 为 \(o(1)\)。向内投影得 \(\rho_{2s_*}^t\)，再以
\[
 e^{ct}\,\|W_{2s_*-t}-W_t\|_1\le C T\sqrt h
\]
比较两份未归一带律，CL4 对两补弧均可用。这里不能直接令 CL6 的 \(s=t\)，因为此时 \((t/T)L\) 可以不大。其次，按补弧的谱展开
\[
 \|Z_T\rho_T^t-H_T S_\beta^t-Z_{2t}P_t\|_1
 \le e^{ct}\left[
     \sum_{i\notin A}|e^{(T-t)\lambda_i}-e^{t\lambda_i}|
          +\sum_{i\in A}e^{t\lambda_i}\right]\le C T\sqrt h .
\]
对每项用 \(\langle|\psi_i|,W_t|\psi_i|\rangle\le e^{ct}\)。扣去已证的平台部分，再用 CL7、CL11 及 \(\|S_\beta^t\|_1\le e^{ct}\) 即得。零宽取边缘。对固定 \(t\)，\(P_t\) 可换成任一固定 \(D>t\) 的 \(\rho_D^t\)，只需补弧有固定正余量。由 CL1，未归一补弧迹范差 \(O(\sqrt h)\)。

还有一个只用单片 \(q\) 的正表示。置 \(F=\sqrt q,\ K_t=e^{-ct}W_t\)。若 \(t\) 在固定正紧段，则
\[
 \boxed{\quad
 \left\|Q^t-K_t(d\omega) F(x)F(y)\right\|_1=o(1),\qquad
      \|K_t F-F\|_2=o(1).
 \quad}                                                         \tag{CL13}
\]
先把 \(S_\beta^t\) 中各系数 \(e^{-t\lambda_i}\) 换成 \(e^{-ct}\)，一范至多付 \(\sum_i\beta_i(e^{t(c-\lambda_i)}-1)=o(1)\)。再用
\(\sum\beta_i\psi_i(x)\psi_i(y)\le F(x)F(y)\)
逐点提高。总质量增加至多 \(1-\sum_i\beta_i e^{-t(c-\lambda_i)}=o(1)\)。最后用 \(K_t\) 收缩即得第二式。右侧原带积分的总质量可以略小于一，归一不影响结论。这也说明在所述近顶单根或混合情形，可取归一的正带律作 \(Q^t\)。当 \(t\asymp1/c\) 且 \(c\to0\)，CL11 不保证 CL13，本稿在这类尺度使用 CL12 和全谱带系数。

## 5　两端真实高态与单片的公共质量

### 5.1　一个短时正核估计

固定普通单片基准 \(\pi=\pi_{2r}\)。仍令 \(t\ge t_0>0,\ t=o(\sqrt h),\ c\ge0,\ ct=O(1)\)。对符合这一条件的 \(t\) 及任意固定 \(v>0\)，逐项用
\(\left|e^{t\lambda}-e^{v\lambda}\right|
 \le C(1+t)|\lambda| e^{\min(t_0,v)\lambda}\)
（正根由 \(ct\) 控制），有
\[
 \begin{gathered}
 \|W_t-W_v\|_{\rm HS}\le C_v(1+t),\qquad
 \|W_t-W_v\|_1\le C_v(1+t)\sqrt h,\\
   Z_t/h=1+o(1),\qquad \|\pi_t-\pi\|_1=o(1),\\
 \left\|\frac{W_t(x,y)^2}{Z_{2t}}-
          \frac{W_v(x,y)^2}{Z_{2v}}\right\|_{L^1(dx\,dy)}=o(1).
 \end{gathered}                                                  \tag{CL14}
\]
常数还可依 \(t_0\) 和 \(ct\) 上端。核的平方在末行逐点取。对角一范由迹范数上控，末行用归一 HS 向量的平方差。对 \(t/2,2t\) 同样适用。

取任意实 Hilbert 值列 \(\mathbf f(x)\)，各列属于正热谱的闭线性张成。假定
\[
   \int\|\mathbf f\|^2+\sum_i(c-\lambda_i)
             \|\langle\psi_i,\mathbf f\rangle\|^2\le C .
\]
列数可增长。固定有限多套这样的列可拼在一起。令 \(X,Y\) 按 \(P_t\) 取首、末片。则
\[
 \boxed{\qquad
    \frac{\mathbf f(X)}{\sqrt{\pi(X)}}-
    \frac{\mathbf f(Y)}{\sqrt{\pi(Y)}}\ \longrightarrow\ 0
       \quad\text{依 }P_t\text{ 概率，取向量范数}.
 \qquad}                                                        \tag{CL15}
\]
这个结论不要求高态在普通稀有集上的质量小。

证明置 \(\Phi=(\sqrt\pi,\mathbf f)\)，\(d(x)=\|\Phi(x)\|\)，\(u(x)=\Phi(x)/d(x)\)。零分母只在零测集任定。取固定小 \(\epsilon>0\) 的正原格步。由能量上端，
\(\langle\mathbf f,(e^{c\epsilon}-W_\epsilon)\mathbf f\rangle\le C\epsilon\)。
对 \(\sqrt\pi\)，它是向量 \((e^{r\lambda_i}\psi_i/\sqrt{Z_{2r}})_i\) 的点范数，故正核给
\(\langle\sqrt\pi,W_\epsilon\sqrt\pi\rangle\ge Z_{2r+\epsilon}/Z_{2r}\)。
CL1 在 \(2r\) 邻域的割线给相同 \(O(\epsilon)\) 能量上端。因此
\[
  \iint W_\epsilon(x,y)d(x)d(y)\|u(x)-u(y)\|^2\,dxdy
   \le 2\langle\Phi,(e^{c\epsilon}-W_\epsilon)\Phi\rangle
   \le C\epsilon .
\]
首步减掉了非负的 \(2\langle d,(e^{c\epsilon}-W_\epsilon)d\rangle\)。半程 Cauchy 又给
\[
 \frac{W_\epsilon(x,y)^2}{Z_{2\epsilon}}
    \le\frac{Z_\epsilon}{Z_{2\epsilon}} W_\epsilon(x,y)
                  \sqrt{\pi_\epsilon(x)\pi_\epsilon(y)} .
\]
把两个平方根换成 \(\sqrt\pi\)，在上式右边的一范代价为 \(o_\epsilon(1)\)，由 CL14、算子范数及 \(\|\sqrt a-\sqrt b\|_2^2\le\|a-b\|_1\)。因 \(d\ge\sqrt\pi\)，再按 CL14 把端点对换为 \(P_t\)，得到 \(E_{P_t}\|u(X)-u(Y)\|^2\le C\epsilon+o_\epsilon(1)\)。先按原限序再送 \(\epsilon\downarrow0\)。在 \(\pi\) 下 \(\mathbf f/\sqrt\pi\) 二阶矩有界，故在两端边缘 \(\pi_{2t}\) 下依 CL14 一致紧。把方向向量的其余坐标除以首坐标，在上述比值有界处一致连续，即得 CL15。没有把随 \(\epsilon\) 增大的 CL1 常数当成统一短时上端。

取 \(\mathbf f=(e^{t\lambda_i/2}\psi_i/\sqrt{Z_t})_i\)。它的平方范数积分为一，能量至多 \(C Z_{t/2}/Z_t\)，因 \(t\ge t_0\) 且 \(ct\) 有界。点范数平方为 \(\pi_t\)。由 CL14，\(\pi_t/\pi\to1\) 在 \(\pi\) 下依概率成立，故也在 \(\pi_{2t}\) 下成立。CL15 给
\[
       \frac{W_t(X,Y)}{Z_t\sqrt{\pi(X)\pi(Y)}}\to1
                        \quad\text{依 }P_t\text{ 概率}.            \tag{CL16}
\]

### 5.2　任意列及全部交叉项

设 \(\mathbf f,\mathbf g\) 都满足 CL15 的前提，取
\[
  dM^t=W_t(d\omega)\langle\mathbf f(x),\mathbf g(y)\rangle,\qquad
  a(y)=\langle\mathbf f(y),\mathbf g(y)\rangle .
\]
这里 \(M^t\) 可有符号，核可不对称。原有限格上 \(W_t(x,y)>0\)，两律使用同一带内桥。CL15–16、比值的一致紧性及 \(Z_{2t}/Z_t\to1\) 得
\[
 \boxed{\quad
   \frac{dM^t}{dP_t}
    =\frac{Z_{2t}\langle\mathbf f(X),\mathbf g(Y)\rangle}{W_t(X,Y)}
    =\frac{a(Y)}{\pi_{2t}(Y)}+o_{P_t}(1).
 \quad}                                                         \tag{CL17}
\]
例如令 \(\mathbf f=\sum_b \mathbf f_b,\ \mathbf g=\sum_d\mathbf g_d\)，各按不交谱带投影。右边保留
\(\sum_{b,d}\langle\mathbf f_b(Y),\mathbf g_d(Y)\rangle\)，包括 \(b\ne d\)。只有全空间积分的正交性不能删掉局部乘积。秩一叠加、带间矩阵元、任意有界能量与总平方和的列族均按这一式作。若有外加插入 \(G\)，必须先核对插入后列的能量或另用 §7 的乘积估计。

若 \(a\ge0\)，且 \(Q\) 是概率律，\(\|Q-M^t\|_1=o(1)\)，任意固定 \(\alpha,\gamma\ge0\) 有
\[
 \int\min(\alpha\,dP_t,\gamma\,dQ)
       =\int\min(\alpha\pi_{2t},\gamma a)+o(1).
                                                                  \tag{CL18}
\]
取密度比后先截到 \([0,\alpha]\)，在有界范围用依概率收敛。一般有号情形只给正部再截断的积分，右边也取 \(a_+\)。CL17 未声称整份密度比一范收敛。高态在普通极小集上的正质量，正是截断不能忽略的原因。

### 5.3　固定时长何时真能分开

取 \(\mathbf f=\mathbf g=(\sqrt{\beta_i e^{-t\lambda_i}}\psi_i)_i\)，能量至多 \(c\)。写 \(\omega_0=\int\min(\pi,q)\)。由 CL12、CL14、CL18，
\[
 \boxed{\begin{aligned}
 1-{\rm TV}(P_t,Q^t)&=\int\min(\pi,q_t)+o(1),\\
 e^{-ct}\omega_0&\le\int\min(\pi,q_t)
     \le\min\{\omega_0,\ \sum_i\beta_i e^{-t\lambda_i}\},\\
 {\rm TV}(\rho_T^t,P_t)
    &=(1-h/Z_T)\big[1-\int\min(\pi,q_t)\big]+o(1).
 \end{aligned}}                                                  \tag{CL19}
\]
末行只对原热权选择使用，按 CL7、CL12 分两份真实条件律。在固定时长，由 CL11，或单取首根，
\[
   \|q_t-e^{-ct}q\|_1=o(1),\qquad
   1-{\rm TV}(P_t,Q^t)=\int\min(\pi,e^{-ct}q)+o(1).
                                                                  \tag{CL20}
\]
同一时间内 \(ct\) 有界，故两源整带 TV 趋一等价于 \(\omega_0\to0\)。后者又等价于存在单片集，普通概率趋零且高态概率趋一，可直接取似然比阈值一。若两源单片 TV 趋零，则整带 TV 为 \(1-e^{-ct}+o(1)\)。若 \(c\to0\)，固定时长不再多给非消失的判别优势。整带和端点对在此比较有同样极限，因为 \(P_t,S_\beta^t\) 的带内桥相同，CL12 只损失 \(o(1)\)。这些结论不单靠 \(\lambda_i>0\) 声称单片可分。

### 5.4　直接用两只普通圆，不限冷圆长度

现在另外取 \(Q^t=\rho_T^t\)，**不分平台和高态**。要求 \(T-t\ge v_0>0\)，仍有 \(t\ge t_0>0,\ t=o(\sqrt h),\ c_+t=O(1)\)，\(c_+=\max(c,0)\)。不要求 \(T=o(\sqrt h)\)，也不要求 \(Z_T\asymp h\)。CL14–17 的谱顶上端可全用 \(c_+\) 代替。对任意固定 \(\alpha,\gamma\ge0\) 有
\[
 \boxed{\qquad
 \int\min(\alpha\,dP_t,\gamma\,d\rho_T^t)
     =\int\min\!\left(\alpha\pi,\,
               \gamma\,\frac{Z_{T-t}}{Z_T}\pi_{T-t}\right)+o(1).
 \qquad}                                                        \tag{CL20a}
\]
只需实际普通单片表和同一减法下的热迹。右侧第二密度可有质量亏损。它逐点至少是 \(e^{-c_+t}\pi_T\)，超过 \(\pi_T\) 的正部积分至多 \(C t/\sqrt h\)。所以对这两个真实圆，整带 TV 趋一也等价于单片 TV 趋一。

证明令 \(p_i(u)=e^{u\lambda_i}/Z_u,\ \lambda_i^-=\max(-\lambda_i,0)\)。\(p(u)\) 随 \(u\) 增大按指数倾斜，故 \(E_{p(u)}\lambda^-\) 非增。可将两份和相乘后按指标对交换，使用 \(\lambda^-\) 与 \(e^{a\lambda}\) 在 \(a\ge0\) 时单调方向相反。由 CL1 和 Cauchy，该期望在 \(v_0\) 已是 \(O(h^{-1/2})\)。另由 \(\log Z\) 凸及 \(v_0/2,v_0\) 割线，
\[
 \frac{Z_{T-t}}{Z_T}\le e^{C t/h},\qquad
 \sum_{\lambda_i<0}\frac{e^{(T-t)\lambda_i}-e^{T\lambda_i}}{Z_T}
       \le t\,\frac{Z_{T-t}}{Z_T}E_{p(T-t)}\lambda^-
       \le C t/\sqrt h.                                         \tag{CL20b}
\]
于是 \((\sqrt{e^{(T-t)\lambda_i}/Z_T}\,\psi_i)_i\) 的总平方和与能量有界。将其作为 CL17 的两套列，\(M^t=\rho_T^t\) 精确成立，CL18 得 CL20a。这里直接对角化的是一条自由补弧，未把两个不同空间盒的指数配对。

为在 §§6–7 共用符号，此种选择令
\[
 \beta_i=p_i(T),\quad r_i=\max(\lambda_i,0),\quad
 q=\pi_T,\quad q_t=\sum_i\beta_i e^{-t r_i}\psi_i^2 .
                                                                  \tag{CL20c}
\]
CL20b 保证 \(q_t\) 距 \((Z_{T-t}/Z_T)\pi_{T-t}\) 的一范为 \(O(t/\sqrt h)\)。在 \(S_\beta^t\) 中也把系数换成 \(e^{-tr_i}\)。与真普通圆带律的一范差至多为 CL20b 负根和的 \(e^{ct}\) 倍，故为 \(O(t/\sqrt h)\)。截断后的有号律一般失去精确归一与跨时长的相容性。其任一单片边缘密度为
\[
   \sum_i\beta_i e^{t(\lambda_i-r_i)}\psi_i^2,
\]
距 \(q\) 的一范至多 \(t E_{p(T)}\lambda^-=O(t/\sqrt h)\)。比较任意两种宽度的子带时，先将较宽带投到较窄带，再借同一真普通圆的边缘比较，一范误差仍为 \(O(t/\sqrt h)\)。

对 §§4–5.3 的原选择仍用 \(r_i=\lambda_i\) 于有权的根。于是 CL21–27、CL30 对未筛选普通圆也成立，CL30 中的速率一律读 \(r_i\)。用 CL20 将所有速率换为 \(c\) 的简化仅用于真首根或 CL11 等近顶分支。若 CL23 成立，可将 CL27 的下界加强到 \(1-Z_{T-t}/Z_T-o(1)\)。确实 CL26 可去掉末片门槛，因 \(q(G_{R_0}^c)\) 的先后上端趋零。再用完整的 \(q-q_t\) 重新作名单外计熵。原先含 \(\min(1,\pi/q)\) 的积分本身不必取这个值。

**可换成长平台参考圆。** 进一步取 \(D=t+w=o(\sqrt h),\ w\ge v_0,\ Z_D=h+o(h)\)。CL20a 的 \(P_t\) 可换为 \(\rho_D^t\)，而且此时不要求 \(c_+ t=O(1)\)。例如在 CL10b 的 \(D=t+r\) 且 \(gL/T\to\infty\) 时适用。这里只主张 CL20a，未在此扩大 §§6–8 的时长。

证明可把固定 \(r\) 缩到不超过 \(v_0,t_0\)，普通单片基准只差 \(o(1)\)。由凸性和固定下端的割线，\(Z_a=h+o(h)\) 对 \(a=t,w\) 成立。再用
\[
 \|W_a-W_r\|_1
   = Z_a-Z_r+2\sum_{\lambda_i<0}(e^{r\lambda_i}-e^{a\lambda_i})
   \le |Z_a-Z_r|+C a\sqrt h=o(h).
\]
固定端点参考为 \(W_r(x,y)^2/Z_{2r}\)，带内用长 \(t\) 的真桥。CL10a 给 \(R_t,R_w\) 在该参考下均到一有 \(o(1)\) 一范误差。乘积依概率趋一，质量为 \(Z_D/Z_{2r}\to1\)，故 \(\rho_D^t\) 到此参考的 TV 趋零。另一份 \(\rho_T^t\) 对参考的密度为
\[
    R_t\,\frac{Z_{2r} W_{T-t}(X,Y)}{Z_T W_r(X,Y)}.
\]
第二因子按 CL17 对**固定 \(r\)** 的端点对计算，所用列与 CL20b 后相同，故在参考概率下等于
\(\frac{Z_{T-t}}{Z_T}\frac{\pi_{T-t}(Y)}{\pi(Y)}+o_{\Pr}(1)\)，并一致紧。乘回 \(R_t\) 后作有界截断，即得断言。没有把长 \(t\) 核的算子范数冒充常数。

### 5.5　有号单根与按绝对值取正的桥

单取非首根时，\(\psi_i(x)\psi_i(y)W_t(d\omega)\) 一般有负部。若按 [CP37](../physical-compression129/README.md) 取绝对值归一的桥，对任意 \(\lambda_i\ge0\) 上的概率权 \(\beta_i\) 定义
\[
 a_i(t)=\langle|\psi_i|,W_t|\psi_i|\rangle,\qquad
 \widehat Q^t=W_t(d\omega)\sum_i\frac{\beta_i}{a_i(t)}
                            |\psi_i(x)\psi_i(y)|.
\]
有 \(e^{t\lambda_i}\le a_i(t)\le e^{ct}\)。在 CL15 证明中各列可用绝对值，因为对每个真实小步长，绝对值只会降低 \(e^{c\epsilon}I_{\rm op}-W_\epsilon\) 的二次型。因此
\[
  1-{\rm TV}(P_t,\widehat Q^t)
       =\int\min\!\left(\pi,\sum_i\frac{\beta_i}{a_i(t)}\psi_i^2\right)
                         +o(1).                                 \tag{CL20d}
\]
其趋零等价于 \(\omega_0\to0\)。此时真正末片边缘 \(\widehat q^t\) 在任意集 \(B\) 上满足
\(e^{-ct}q(B)\le\widehat q^t(B)\le e^{ct}\sqrt{q(B)}\)，前者用 \(W_t|\psi_i|\ge e^{t\lambda_i}|\psi_i|\)，后者用 Cauchy。这也等价于该真实末片与普通单片渐近分离。远离首根时 \(\widehat q^t\) 未必等于 \(q\)，不能把不同宽度的此类桥当作同一个平稳过程。§§6–8 中使用的是 CL12 或 CL20c 的真过程，没有把远离首根的有号单根逐项改成正路径。

## 6　可实现的共同部分和短名单

### 6.1　一次选好单片号

下面直接从 CL14–16 构造一套单片号 \(J\)。也可对照 [单片 C5–10](../physical-label118/CIRCLE.md)。这里只要求消失误差，不需它的短时速率。\(J\) 与 §2 的端片对号 \(a\) 分开使用。

记 \(\ell(dx)=Z_{2r}\pi(x)\,dx,\ \varphi(x)=W_r(x,\cdot)/\sqrt{Z_{2r}\pi(x)}\)，以及
\(R(x,y)=\langle\varphi(x),\varphi(y)\rangle\in[0,1]\)。
由 CL16 在 \(2r\) 的结论，\(\iint R^2(1-R)d\ell\,d\ell=o(h)\)。又
\(\int R(x,y)^2d\ell(y)=W_{4r}(x,x)/W_{2r}(x,x)\)，到一的距离在 \(\ell\) 下积分 \(o(h)\)，由 CL14。选 \(\eta\downarrow0\) 足够慢，使删除 \(\ell\) 质量 \(o(h)\) 后，每个余点这两个行误差都至多 \(\eta\)。令 \(\Delta=\eta^{1/4}\)。余点 \(x\) 在 \(\|\varphi(x)-\varphi(y)\|\) 下的闭 \(\Delta\) 球有 \(\ell\) 质量至少 \(1-\eta-2\eta/\Delta^2\)，因球外 \(1-R>\Delta^2/2\)。闭 \(2\Delta\) 球有质量至多 \((1+\eta)/(1-2\Delta^2)^2\)。

贪取余点中两两距离大于 \(2\Delta\) 的极大中心集，内球不交且总质量有限，故有限步可以停止。先把全部内球分给各中心，再把未分的余点给距离至多 \(2\Delta\) 的首个中心。其余点记 \(*\)。得可测单片类 \(C_j\)，令 \(J(x)=j\) 于 \(C_j\)，\(p_j^0=\pi(C_j)\)，\(\mu_j=\pi|_{C_j}/p_j^0\)（零质量略去）。于是
\[
 \boxed{\begin{gathered}
   \pi(C_*)=o(1),\qquad
       \sup_{j\ne *}|h p_j^0-1|=o(1),\\
 \left\|{\cal L}_{P_t}(X,Y)-
       \sum_j p_j^0\,\mu_j\otimes\mu_j\right\|_1=o(1).
 \end{gathered}}                                                 \tag{CL21}
\]
在同一非星类内 \(R\ge1-8\Delta^2\)，故 \(P_{2r}\) 两端密度与上式混合的比为
\(Z_{2r}^2 p_j^0 R^2/Z_{4r}=1+o(1)\) 一致成立。其余质量自动趋零，再用 CL14。类数为 \(h+o(h)\)，不要求恰为 \(h+O(1)\)。正时间核对端点各自的点规变不变，故此构造可用规不变读数。这里未要求对两端各自的格平移也严格不变。

### 6.2　同号时的整带条件核

写 \(\mathcal D=\{J(X)=J(Y)\ne *\}\)。固定 \(R_0>1\)，令
\[
 G_{R_0}=\{y:J(y)\ne *,\ q(y)\le R_0\pi(y),\
                  1/2\le\pi_{2t}(y)/\pi(y)\le2\},
 \qquad E_{R_0}=\mathcal D\cap\{Y\in G_{R_0}\}.
\]
\(\pi_{2t}(G_{R_0}^c)\le1/R_0+o(1)\)。则
\[
 \boxed{\quad
 \left\|Q^t|_{E_{R_0}}-
       1_{G_{R_0}}(Y)\frac{q_t(Y)}{\pi_{2t}(Y)}P_t\right\|_1
          =o_{R_0}(1).
 \quad}                                                         \tag{CL22}
\]
确实在这个事件上，CL17 的有符号密度比有二阶矩上端
\[
  \int_{E_{R_0}}\!\left|\frac{dS_\beta^t}{dP_t}\right|^2dP_t
  \le Z_{2t}\sum_{j\ne *}q(C_j)q(C_j\cap G_{R_0})\le C R_0 .
\]
分母的 \(W_t^2\) 被端点联合密度完全消去。故依概率误差在该事件上可升为一范。右侧比值至多 \(2R_0\)，用 CL21 删除右侧的同号限制，再用 CL12。这个证明也适用于将 \(e^{-t\lambda_i}\) 换为任意 \([0,1]\) 系数，同时替换两侧的谱和，左侧直接用对应有符号律。

若
\[
  \lim_{R_0\to\infty}\limsup_n
       \int_{\{q>R_0\pi\}}q=0,                                    \tag{CL23}
\]
则任意 \(\pi\) 概率趋零的集列，其 \(q\) 概率也趋零，因
\(q(B)\le R_0\pi(B)+q\{q>R_0\pi\}\)。
反过来，若 CL23 失败，可取 \(\epsilon>0,\ R_k\uparrow\infty\) 和严格递增的层 \(n_k\)，使该层 \(B_{n_k}=\{q>R_k\pi\}\) 的 \(q\) 概率按 §1 的先后上端大于 \(\epsilon\)。在其余层取空集。由 \(\pi(B_{n_k})\le1/R_k\)，这违反上述小集条件。故两条件等价，也可将 \(\pi,q\) 各自换成一范相差 \(o(1)\) 的概率律。

此时 CL22 可删去两处 \(G_{R_0}\)，先固定门槛取层限再放大门槛。对有号版本，删去的左侧一范至多 \(e^{ct}\sqrt{q(G_{R_0}^c)}\)，因逐点绝对值由 \(W_t(d\omega)\sqrt{q(x)q(y)}\) 支配。右侧至多付 \(q(G_{R_0}^c)\)。无须 CL23 也可以选 \(R_0\to\infty\) 足够慢，同步保留 CL22 和 \(P_t(E_{R_0})\to1\)。

### 6.3　整带的二源试验可还原到单片加一个额外结果

在普通源与高态源之间作一次选择。另一个试验的报告空间为一张片及独立于该空间的一个额外符号 \(\bot\)，两源分布分别为
\[
      \boxed{\quad
       \pi_{2t}(y)\,dy,\qquad
       q_t(y)\,dy+\big(1-\textstyle\int q_t\big)\delta_\bot .
      \quad}                                                     \tag{CL24}
\]
这里符号表示一旦收到便能确定高态源。两个试验各自都能用同一套不依赖真实来源的概率核模拟另一个，在两源下总变差误差均趋零。

取 CL22 末尾的慢增门槛。整带向单片模拟时，在 \(E_{R_0}\) 直接报末片，余下时按 CL24 第二源在 \(G_{R_0}^c\cup\{\bot\}\) 的限制归一抽。反向在 \(G_{R_0}\) 按 \(P_t\) 给定末片的真条件律补全，其余按 \(Q^t\) 给定 \(E_{R_0}^c\) 的真条件律抽。零分母时任定。对普通源，误差由两个删去概率控制。对高态源，CL22 同时给保留子律的一范和两份余量的总质量差。这证明所述两向模拟。模拟核可用原联合表预计算，未证明低成本采样。在 CL20 的近顶条件下固定 \(t\)，可把高态源简化成以概率 \(e^{-ct}\) 报 \(q\) 的一张片，其余报 \(\bot\)。

### 6.4　给完整起始片仍要猜换号后的新号

令 \(R_0\) 先固定，\(B_\epsilon\) 为只许首末同一非星号的短段核，
\(B_\epsilon=\sum_{j\ne *}1_{C_j} W_\epsilon 1_{C_j}\)，两处指示作乘法算子。由 CL14、CL21 有
\[
       \langle\sqrt\pi,B_\epsilon\sqrt\pi\rangle\to1
                       \qquad(\epsilon>0\text{ 固定}).
\]
展开可直接验证。在同号块上将 \(W_\epsilon/\sqrt{Z_{2\epsilon}}\) 换成 CL21 混合密度的平方根，二范误差 \(o(1)\)。配对权 \(\sqrt{Z_{2\epsilon}\pi(x)\pi(y)}1_{\mathcal D}\) 的平方积分为 \(Z_{2\epsilon}\sum_{j\ne *}(p_j^0)^2=O(1)\)。换后积分 \(\sqrt{Z_{2\epsilon}}\sum_{j\ne *}(p_j^0)^{3/2}\to1\)。因 \(0\preceq B_\epsilon\preceq e^{c\epsilon}I\)，
\(\|(B_\epsilon-I)\sqrt\pi\|_2^2\le e^{c\epsilon}-1+o_\epsilon(1)\)。对 \(W_\epsilon\) 用 CL15 证明中的平方根能量界，故
\[
 \limsup_n\|(W_\epsilon-B_\epsilon)\sqrt\pi\|_2
                       \le C\sqrt\epsilon .                      \tag{CL25}
\]
这里 \(W_\epsilon-B_\epsilon\) 逐点非负，不需要它正半定。

给出完整 \(X\)，可按 \(X\) 任取一个至多 \(m_0\) 个单片号的名单 \(\mathcal L(X)\)，允许随机化。若 \(m_0=o(h/t^2)\)，则
\[
 \boxed{\begin{aligned}
  Q^t\{Y\in G_{R_0},\,J(Y)\ne J(X),\,J(Y)\in\mathcal L(X)\}
     &=o_{R_0}(1),\\
  Q^t\{Y\in G_{R_0},\,J(Y)\ne J(X)\}
     &=\int_{G_{R_0}}(q-q_t)+o_{R_0}(1).
 \end{aligned}}                                                 \tag{CL26}
\]
第一行先用 CL12 把端点律换成有号积分，绝对值上控用 \(W_t F(x)F(y)\)。分 \(W_\epsilon\) 与 \(W_t-W_\epsilon\)。前者在异号且末片通过时由 CL25 至多付 \(C\sqrt{R_0\epsilon}+o_\epsilon(1)\)。后者由 CL14 及 Cauchy 至多
\(C_\epsilon(1+t)\sqrt{C R_0 m_0/h}\)，因独立 \(q\otimes q\) 下，名单内通过的末片质量至多 \(C R_0m_0/h\)。先过原限再送 \(\epsilon\downarrow0\)。第二行由末片边缘和 CL22。此论证没有预设 CL23。

置 \(D_t=h/t^2\to\infty\)，\(H_Q\) 为自然对数条件熵。于是
\[
 \boxed{\quad
 \frac{H_{Q^t}(J(Y)\mid X)}{\log D_t}
    \ge\int \min(1,\pi/q)\,(q-q_t)-o(1).
 \quad}                                                         \tag{CL27}
\]
零分母项取零。取 \(m_0=\lfloor D_t/\log D_t\rfloor\) 个后验最大的号，其余每个的条件概率至多 \(1/m_0\)。按 CL26 对名单外质量计熵。在 \(G_{R_0}^c\) 上右侧积分至多 \(1/R_0+o(1)\)，再放大门槛即得。在 CL20 的近顶条件下，固定时长右端为 \((1-e^{-ct})\omega_0-o(1)\)。特别 \(c\ge c_*>0\) 时，若能另证一个固定正时长的真实条件熵为 \(o(\log h)\)，就能推出单片可分。这里的标签取自普通单片，条件律为真高态或原冷圆的实际限制。原先只知普通短圆内几乎总同号，不能据此给高态条件熵上端。

**保留整个过去。** CL26–27 还允许给预测者完整过去原带 \(\mathcal F_{[-a,0]}\)，其中 \(0\) 为 \(X\) 所在时刻，\(a+t\) 满足原来的总时长条件。若取 CL20c，要求 \(T-a-t\ge v_0\)。用总带的有号展开，绝对值上控时在首、末片放 \(F=\sqrt q\)。对短核项，CL25 的左侧试向量成为 \(W_a F\)，范数至多 \(e^{ca}\)（\(a=0\) 取 \(F\)）。对差核项，固定到 \(X\) 为止的原带后，先按名单对末片用 Cauchy，至多
\(\sqrt{C R_0m_0/h}\,\|(W_t-W_\epsilon)(X,\cdot)\|_2\)。
再对过去积分，用 \(\|W_a F\|_2\|W_t-W_\epsilon\|_{\rm HS}\) 即可。其余推导不变。

若有 CL23，且 \(\log(1+t)=o(\log h)\)，则
\[
 \frac{H_Q(J(Y)\mid\mathcal F_{[-a,0]})}{\log h}
      =\sum_i\beta_i(1-e^{-t r_i})+o(1).
                                                                  \tag{CL27a}
\]
下端去掉门槛后直接用全部异号质量。上端先给是否异号的一位信息，同号时已经知道末号，异号时至多再用 \(\log(h+o(h))\)。CL20c 的普通圆可直接读作 \(1-Z_{T-t}/Z_T+o(1)\)。

## 7　多个能带和全部换号时刻

本节加用 CL23，结论涉及任意预定的有限个时刻。时间间隔 \(t_j\) 有固定正下端，总长 \(t=o(\sqrt h)\)，\(ct=O(1)\)。允许一并使用各个非空间隔和。以下指的是 §6 的单片号。它不等同于 §3 网格的两片读法。

### 7.1　同号约束在每条高根上如何作用

对所需每个时距 \(v\)，按 CL14、CL21，
\[
 \sum_{j\ne *}\left|\int_{C_j} W_v(x,x)\,dx-1\right|=o(h).
\]
仅删去 \(o(h)\) 个号，余下共同集合记 \(I\)，使每个该积分至多 \(1+o(1)\)，对所取有限组同时成立。这些删号连同星号在 \(q\) 下质量为 \(o(1)\)。令
\[
 B_v=\sum_{j\in I}1_{C_j}W_v1_{C_j}.
\]
它是块对角正半定算子，范数至多最大块迹，故 \(\|B_v\|_{\rm op}\le1+o(1)\)。对 CL22 的有号版本把系数全部换成一，CL23 允许去门槛。再删号只付 \(o(1)\)，由此
\[
 \boxed{\quad
 \sum_i\beta_i\langle\psi_i,B_v\psi_i\rangle=1+o(1),\qquad
 \sum_i\beta_i\|(B_v-I_{\rm op})\psi_i\|_2^2=o(1).
 \quad}                                                         \tag{CL28}
\]
第二式用 \(B_v^2\preceq(1+o(1))B_v\)，\(I_{\rm op}\) 是恒等算子。没有要求每条轻权根的误差单独趋零。

### 7.2　不丢中间投影

设 \(0=u_0<u_1<\cdots<u_m=t,\ t_j=u_j-u_{j-1}\)。指定一组相邻同号指标 \(b_j\in\{0,1\}\)，一表示同号。对应的转移算子先取 \(O_j=B_{t_j}\) 或 \(W_{t_j}-B_{t_j}\)。删号位置归入后者，与真实同号指标只差 \(o(1)\) 概率，因有限多个时刻的边缘均在一范内趋于 \(q\)。CL12 的有号表示给出模式概率
\[
    \sum_i\beta_i e^{-t\lambda_i}
       \langle\psi_i,O_1\cdots O_m\psi_i\rangle+o(1).
\]
这里若 \(P_d\) 是谱带投影，中间每一处插入的是 \(\sum_d P_d=I_{\rm op}\)，要包括其余谱和零空间。以两段为例，所有 \(\langle\psi_i,O_1P_dO_2\psi_i\rangle\) 都在内。一般不能只把 \(d\) 取为 \(i\) 所在带。为免随带数累积，置 \(a_{ji}=1\) 或 \(e^{t_j\lambda_i}-1\)，逐列用完整乘积恒等式
\[
  (O_1\cdots O_m-\textstyle\prod_j a_{ji})\psi_i
    =\sum_j\Big(\prod_{\ell>j}a_{\ell i}\Big)
           O_1\cdots O_{j-1}(O_j-a_{ji}I_{\rm op})\psi_i .
                                                                  \tag{CL29}
\]
每个最右误差向量等于 \(\pm(B_{t_j}-I_{\rm op})\psi_i\)。前缀范数及系数对固定 \(m\) 有界，用 CL28 和 Cauchy 控制全部交叉项的合计。对 CL20c 的普通圆，前面补弧系数及 \(a_{ji}\) 中都用 \(r_i\)。最右误差向量在选 \(W_{t_j}-B_{t_j}\) 时另有 \((e^{t_j\lambda_i}-e^{t_jr_i})\psi_i\)，按 \(\beta\) 加权的范数和至多 \(t_j E_{p(T)}\lambda^-=o(1)\)。故
\[
 \boxed{\quad
 \Pr_{Q^t}\!\left\{1_{\{J(X_{u_{j-1}})=J(X_{u_j})\}}=b_j,\
                         1\le j\le m\right\}
   =\sum_i\beta_i\prod_{j=1}^m
       (e^{-t_j r_i})^{b_j}
       (1-e^{-t_j r_i})^{1-b_j}+o(1).
 \quad}                                                         \tag{CL30}
\]
右边在同一条根上连乘。把全部根平均后再按段相乘，通常会算错。任意两个时刻同号的概率与它们之间每个相邻对都同号的概率同为
\(\sum_i\beta_i e^{-(u_b-u_a)r_i}+o(1)\)。后一个事件包含于前一个。对有限时刻求并，故离开后又回到旧号的概率趋零。这也给出整个相等关系的分布。

若 \(c>0,\ c\sqrt h\to\infty\)，按 \(u=ct\) 计时，令 \(\sum_i\beta_i\delta_{r_i/c}\) 沿子列弱收敛于 \(\kappa\)（支撑在 \([0,1]\)）。原热权情形由 CL11 有上述尺度。对 CL20c 的未筛选普通圆，所观察的总时长 \(U/c\) 仍须满足 \(T-U/c\ge v_0\)。在每个预定有限分割上，先取原先后限，再加细 \(u\) 的网格，长度 \(U\) 的换号计数收敛到以 \(\kappa\) 混合的 Poisson 计数。确实给定速率 \(a\) 后，等分 \(m\) 段对应二项参数 \(m,1-e^{-aU/m}\)，生成函数趋于 \(\exp[aU(z-1)]\)。多个不交区间按同一个 \(a\) 连乘后积分。若取真首根，\(a=1\)。若取 CL11 的非平台分支且 \(c\ge c_*>0\)，则 \(\kappa=\delta_1\)。未筛选普通圆还可有零速率权。这是先有限时刻、后细网的结论。没有数遍随格距加细的全体原始时间层，也没有把未看见的往返一律当成不存在。

## 8　固定个数的完整原片和真实带内桥

本节先对固定正紧时距使用 CL31–35，§8.3 单列可变时距。§8.2 需要 CL23 和 CL13，所以对 CL20c 的未筛选普通圆须另验近首根条件。以下先证明一个仅用普通核的比较。记
\[
   e_j(x)=1_{C_j}(x)\sqrt{\pi(x)/p_j^0},\qquad
   \Pi=\sum_j |e_j\rangle\langle e_j| ,
\]
包括有正质量的星号。它是算子正交投影，且核逐点非负，\(\Pi\sqrt\pi=\sqrt\pi\)。对 \(\mathbf f\) 如 CL15，向量的每个分量都用同一 \(\Pi\)，有
\[
 \boxed{\qquad
 \int\sqrt\pi\,\|(I_{\rm op}-\Pi)\mathbf f\|=o(1).
 \qquad}                                                        \tag{CL31}
\]
若 \(\|\mathbf f(x)\|^2dx\) 还满足 CL23 型的小集条件，则左侧可换成 \(\|(I_{\rm op}-\Pi)\mathbf f\|_{L^2}\)。证明把 CL15 的两点结论按 CL21 转到同号独立重抽。其边缘都是 \(\pi\)，差的二阶矩有界，故一阶矩趋零。小集条件另给平方的一致可积性，此时二阶矩也趋零。给首片取条件均值，正是对 \(\mathbf f/\sqrt\pi\) 取类内平均，再乘 \(\sqrt\pi\) 即 \(\Pi\mathbf f\)。

### 8.1　普通核的加权一范

令 \(\|D\|_{\pi,1}=\iint\sqrt{\pi(x)\pi(y)}|D(x,y)|\,dxdy\)，绝对值逐点取。对固定正时长 \(v\)，
\[
 \boxed{\qquad \|W_v-\Pi W_v\Pi\|_{\pi,1}=o(1).\qquad}           \tag{CL32}
\]
先取固定小 \(\epsilon>0\)，把 \(D=W_v-W_\epsilon\) 的整行视作 \(\mathbf f\)。由 CL1，其平方和和能量合计
\(\sum_i(1+c-\lambda_i)(e^{v\lambda_i}-e^{\epsilon\lambda_i})^2=O_{v,\epsilon}(1)\)。
例如用中值公式抽出 \(\lambda_i^2\)，负尾再用半个正时长吸收 \(1+|\lambda_i|\)。CL31 后对另一端用 Cauchy，得 \(\|(I_{\rm op}-\Pi)D\|_{\pi,1}=o_\epsilon(1)\)，另一侧用对称性。左右乘 \(\Pi\) 在此一范都是收缩，故 \(D-\Pi D\Pi\) 也受控。

剩余短时项用 CL25 前的平方根比较。在 \(\mathcal D\) 内，
\(\|1_{\mathcal D}(W_\epsilon-\Pi)\|_{\pi,1}=o_\epsilon(1)\)。
具体地，将 \(W_\epsilon/\sqrt{Z_{2\epsilon}}\) 换成同号混合的平方根后，所剩误差为
\(\sum_{j\ne *}p_j^0|\sqrt{Z_{2\epsilon}p_j^0}-1|\)。
在外部，\(\Pi\) 的加权质量只有 \(p_*^0=o(1)\)，而 \(W_\epsilon\) 的质量至多 \(e^{c\epsilon}-1+o_\epsilon(1)\)，因为内侧质量趋一。故
\[
 \|W_\epsilon-\Pi W_\epsilon\Pi\|_{\pi,1}
       \le 2\|W_\epsilon-\Pi\|_{\pi,1}
       \le 2(e^{c\epsilon}-1)+o_\epsilon(1).
\]
先按原限序再送 \(\epsilon\downarrow0\) 得 CL32。此处对 \(D\) 的能量上端可随 \(v\) 增大，CL32 没有用于 \(v\asymp1/c\to\infty\)。

### 8.2　由真标签转移表恢复固定网格

置 \(F=\sqrt q,\ K_v=e^{-cv}W_v\)。由 CL31 的二范版用 \(\mathbf f=(\sqrt{\beta_i}\psi_i)_i\)，再对同号重抽用点范数的收缩性，得 \(\|(I_{\rm op}-\Pi)F\|_2=o(1)\)。又由 CL23 和 CL32，
\[
    \iint F(x)F(y)|K_v-\Pi K_v\Pi|(x,y)\,dxdy=o(1).
\]
确实先将两端都限到 \(F\le\sqrt{R_0\pi}\)，用 \(R_0\) 倍的 CL32，外部各以两个非负核的算子范数及 \(F\) 的二范尾支付。令
\(v_j^F=\langle e_j,F\rangle,\ D_v(j,k)=\langle e_j,K_v e_k\rangle\)。
结合 CL13 及对两端 \(F\) 的二范替换，
\[
 \left\|{\cal L}_{Q^v}(X,Y)
     -\sum_{j,k}v_j^F D_v(j,k)v_k^F\,\mu_j\otimes\mu_k\right\|_1=o(1).
                                                                  \tag{CL33}
\]
对 \(D_v\) 的求和包含一切 \(j,k\)，不只同号项。把系数换成这两片在真实高态上的标签联合表也只多付 \(o(1)\)，将 CL33 对标签取边缘即可。

为证明全网格结论，设 \(R_v(x,dy)=K_v(x,y)F(y)\,dy/(K_vF)(x)\)，分母为零处任定。这是一族概率转移，暂不假定精确半群关系。由 CL13，
\[
 \|q(dx) R_v(x,dy)-F(x)K_v(x,y)F(y)\,dxdy\|_1
       \le\|K_vF-F\|_2=o(1),\qquad
    \|q R_v-q\|_1=o(1).                                         \tag{CL34}
\]
在固定网格上从 \(q\) 依次用 \(R_{t_j}\)，各时刻边缘仍距 \(q\) 为 \(o(1)\)。在每片 \(F>0\) 的支撑内，CL13 正积分相对这条链的密度为
\(\prod_{j=1}^m(K_{t_j}F)(X_{u_{j-1}})/F(X_{u_{j-1}})\)。
每项在 \(q\) 下到一的二阶误差至多 \(\|K_{t_j}F-F\|_2^2\)，故乘积在链下依概率趋一。两边质量都趋一，取共同质量可知一范差趋零，包括可能在支撑外的部分。

最后只用 \(Q^t\) 在原网格上的真实两片标签联合表。以其首片标签律作初始律，按每对相邻片表给定前一号的条件行作转移。零质量行任定。得到的链记作 \((J_0',\ldots,J_m')\)。从每一号 \(J_j'\) 独立按 \(\mu_{J_j'}\) 抽整片。则
\[
 \boxed{\quad
 \left\|{\cal L}_{Q^t}(X_{u_0},\ldots,X_{u_m})
        - E\!\left[\bigotimes_{j=0}^m\mu_{J_j'}\right]\right\|_1=o(1).
 \quad}                                                         \tag{CL35}
\]
确实各相邻真边缘按 CL12 可用相应宽度的 \(S_\beta^{t_j}\)，后者由两侧分别作用本征函数得到。CL33–34 说明把 \(R_{t_j}\) 换成先按当前片号查该条件行再抽 \(\mu\) 的转移，按 \(q\) 平均的一范代价 \(o(1)\)。这里先把 CL33 取首片边缘，可把首片的类内重抽混合换成 \(q\)。在整链从右向左替换，未改前缀的末片边缘距 \(q\) 为 \(o(1)\)，故合计仍为 \(o(1)\)。初始片同理。给两邻片后按原桥独立补齐各段，则整条带也距 \(Q^t\) 为 \(o(1)\)，因为 CL13 的正积分正好如此补齐。该证明不从逐对边缘接近直接推断联合律接近。

CL35 只处理固定正紧时距和固定片数。CL30 则只要求所给增长尺度，但只恢复换号及回访关系。若不同根的 \(\lambda_i/c\) 各有正权，后者不必给出单片号的 Markov 转移。两者都没有把时间转移的速率认作整圆热浴的谱隙。

### 8.3　给出整条补弧，猜中间一张片

这里无需 CL23 或 CL13，时长可用 §7 的增长尺度。依次取 \(X,Y,Z\) 三张片，间隔 \(v,w\) 均有固定正下端，\(v+w=o(\sqrt h),\ c_+(v+w)=O(1)\)。取 CL12、真首根态或 CL20c 的普通圆，后者要求 \(T-v-w\ge v_0\)。令 \(\mathcal F_{\rm out}\) 为首、末片以及整条补弧的**全部原边**生成的信息。对首根平稳过程，取含两端的任意有限长的完整过去和未来。CL35a 的名单上界也适用于任意较少的外部信息。记
\[
 \begin{split}
 \Gamma_R&=\{J\ne *,\ q\le R\pi\},\qquad
 \mathcal A=\{J(Y)\notin\{J(X),J(Z)\}\},\\
 b_{v,w}(y)&=\sum_i\beta_i(1-e^{-v r_i})(1-e^{-w r_i})\psi_i(y)^2.
 \end{split}
\]
\(R>1\) 固定。以下两式用**同一份**三片联合律，
\[
 \boxed{\begin{aligned}
  \Pr_Q(\mathcal A,\ Y\in\Gamma_R)
       &=\int_{\Gamma_R} b_{v,w}+o_R(1),\\
  \Pr_Q(\mathcal A,\ Y\in\Gamma_R,\
          J(Y)\in\mathcal L(\mathcal F_{\rm out}))&=o_R(1)
               \qquad (|\mathcal L|\le m_0=o(h/(v^2w^2))).
 \end{aligned}}                                                 \tag{CL35a}
\]

**保留中间乘积。** 取 \(B_v^0\) 为所有非星号的同号核，\(\Pi^0\) 为相同各类的投影之和。由 CL21 的平方根比较及类质量一致上端，
\(\|B_v^0-\Pi^0\|_{\rm HS}^2=o(h)\)。确实在同号块上将 \(W_v\) 换成
\(\sqrt{Z_{2v}}\) 乘混合密度平方根后，只剩逐块因子 \(\sqrt{Z_{2v}p_j^0}=1+o(1)\)。置 \(\Psi=(\sqrt{\beta_i}\psi_i)_i\)。则
\[
 \int\sqrt\pi\,\|(B_v^0-\Pi^0)\Psi\|
   \le \|B_v^0-\Pi^0\|_{\rm HS}
       \Big(\sum_{j\ne *}p_j^0 q(C_j)\Big)^{1/2}=o(1).
\]
CL31 及 \(\pi(C_*)=o(1)\) 故给 \(B_v^0\Psi/\sqrt\pi-\Psi/\sqrt\pi\to0\) 依 \(\pi\) 概率。\(w\) 同理。三片同号且非星在 \(Y\) 的有号密度是
\(\sum_i e^{-(v+w)r_i}(B_v^0\Psi)_i(Y)(B_w^0\Psi)_i(Y)\)。
除以 \(\pi\) 后，到 \(q_{v+w}/\pi\) 的差依 \(\pi\) 概率趋零，因为两个向量比值都紧。真子律一范只差 \(o(1)\)，又由真 \(Y\) 边缘上控，后者距 \(q\) 为 \(o(1)\)。故在 \(\Gamma_R\) 上误差一范趋零，具体可先把真实比值截到 \(R\)，其上方超额积分为 \(o(1)\)。两份相邻同号分别用 CL22，去掉对 \(\pi_{2v}/\pi,\pi_{2w}/\pi\) 的附加门槛只付 \(o_R(1)\)。容斥即得首行。

**先给两张端片。** 对名单 \(\mathcal L(X,Z)\)，有号展开的绝对上控为
\(F(x)W_v(x,y)W_w(y,z)F(z)\)。取 \(D_s=W_s-W_\epsilon\)，\(d_s(y)=\|D_s(y,\cdot)\|_2\)，\(s=v,w\)。给定大数 \(M\)，先从 \(\Gamma_R\) 删除以下任一条件不满足的 \(y\)，
\[
 (W_v+W_w+W_\epsilon)F(y)\le M\sqrt{\pi(y)},\qquad
 d_v(y)\le M\, C_\epsilon(1+v)\sqrt{\pi(y)} .
\]
\(C_\epsilon\) 用 CL14 的 HS 常数。删去的普通质量 \(O(M^{-2})\)，真 \(Y\) 质量至多 \(O(R/M^2)+o(1)\)。这个删除在真概率上先作。两条弧的逐点积由三项上控，
\[
  W_\epsilon(x,y)W_w(y,z)
  +(W_v+W_\epsilon)(x,y)W_\epsilon(y,z)
  +|D_v(x,y)D_w(y,z)|.
\]
前两项各有一条短弧异号，用保留的第一门槛及 CL25，合计上端 \(C M\sqrt\epsilon+o_\epsilon(1)\)。因 \(\Gamma_R\) 排除星号，先从名单中删去星号。余下名单在每对 \(x,z\) 下的普通单片质量至多 \(Cm_0/h\)，由 CL21 即得。末项对三点用 Cauchy，前一因子取 \(F(x)F(z)\sqrt{\pi(y)}\) 乘名单限制，后一因子取双差乘积除以 \(\sqrt{\pi(y)}\) 及保留条件。故费用至多
\[
   \sqrt{C m_0/h}\left(\int_{\text{保留}}
           d_v(y)^2 d_w(y)^2/\pi(y)\,dy\right)^{1/2}
       \le C_\epsilon' M(1+v)(1+w)\sqrt{m_0/h}.
\]
先过原先后限，再送 \(\epsilon\downarrow0\)，最后 \(M\to\infty\)。这是对名单可同时依赖两端的上端。

**再给整个外部。** 普通圆和首根态给 \(X,Z\) 后，内部弧使用原桥且和外部独立，故外部名单相当于一份只给 \(X,Z\) 的随机名单。CL12 的冷圆非平台条件律不能直接使用这个独立性。先在未筛的 \(T\) 圆上把外部名单换成上述端片随机名单。后者在非平台分支上的目标概率由已证第二行趋零，在平台分支上连 \(\mathcal A\) 也只有 \(o(1)\) 概率。末点用 CL12 的 \(P_{v+w}\) 比较，其相邻片联合核由 CL14、CL21 以两段 HS 比较即得同号。故在未筛圆上原名单的目标概率趋零，最后用 \(\Pr_T(\mathcal P^c)\) 的正下端控制条件概率。这一步没有在给定整圈验收位以后假定桥不变。

例如有 CL23 且 \(v,w\) 固定，删去 \(\Gamma_R\) 仍成立。外部名单即使长达 \(o(h)\) 也不能在两端所报的两个号之外再多猜中非消失的质量。而
\[
 \boxed{\quad
  \frac{H_Q(J(Y)\mid\mathcal F_{\rm out})}{\log h}
       =\int b_{v,w}+o(1).
 \quad}                                                         \tag{CL35b}
\]
下端用 \(\lfloor h/\log h\rfloor\) 长的后验名单，给较少的外部信息仍成立。上端用到 \(J(X),J(Z)\) 都可由所给信息确定。先给出是否发生 \(\mathcal A\) 的一位信息，在 \(\mathcal A^c\) 上只剩至多两个候选号，在 \(\mathcal A\) 上至多有 \(h+o(h)\) 个。对 CL11 分支或真首根，此系数为 \((1-e^{-cv})(1-e^{-cw})+o(1)\)。对 CL20c 可直接取
\(1-(Z_{T-v}+Z_{T-w}-Z_{T-v-w})/Z_T+o(1)\)，由 CL20b 即得。没有 CL23 时，用 CL35a 的固定门槛仍得下端 \(\int\min(1,\pi/q)b_{v,w}-o(1)\)。

## 9　边界、反查和仍需原 Wilson 输入的地方

### 9.1　时间核对照

以下底测度取计数测度。有限正核表只检验保留的时间半群命题。需要无原子片时，可把每个状态附上一个独立的单位区间坐标，每次转移在这个坐标上使用常数一核。端点对标签可取两状态相同时报原号，对不同时任取对称值。四段全同误差为 \(O(1/h)\) 的例子也可按总概率 \(O(1/h)\) 重配到等权。

**平方根边界。** \(h\) 为偶数，取对角指数一半 \(h^{-1/2}\)，一半 \(-h^{-1/2}\)。CL1 成立。取 \(T=\sqrt h,\ t=T/4\)，则 \(Z_T/h=\cosh 1,\ Z_{2t}/h=\cosh(1/2)\)。两份原带只读出一个不动的号，TV 为 \((\tanh 1-\tanh(1/2))/2\)，与 \(1-1/\cosh 1\) 不同。严格正版本给生成元加 \(h^{-3}\mathbf 1\mathbf 1^*/h\)。按 Duhamel 公式，任意 \(s\le T\) 的核算子范数改变量 \(O(s h^{-3})\)，迹改变量 \(O(hs h^{-3})\)。各条路径权逐点增大，新增总质量只占 \(o(1)\)，两种 TV 极限不变。这个例子给 CL6 的统一范围边界，不排除另有额外谱条件可越过该尺度。

**均匀重抽。** 令 \(\Pi_0=\mathbf 1\mathbf 1^*/h\)，固定 \(b>0\)，
\[
       W_v=I_{\rm op}+(e^{bv}-1)\Pi_0 .
\]
\(T=\log h/b\) 给 \(Z_T=2h-1\)。首根态与普通圆单片都均匀。首根态在 \(t\) 后仍为原号的概率为 \(e^{-bt}+(1-e^{-bt})/h\)，而 \(P_t\) 在固定时长几乎必同号。故两片 TV 趋 \(1-e^{-bt}\)。这也与 [#118 §7 的均匀重抽](../physical-coexist118/README.md) 一致。相反，令 \(\Pi_0\) 换成严格正的单位向量 \(v\) 的秩一投影，\(v_1^2=1-h^{-1}\)，其余等分 \(h^{-1}\)。谱表完全相同，首根单片在第一号的概率趋一，普通单片在该号的概率 \(O(1/h)\)。单凭热迹不能替代 CL19 的单片项。

**整圈报同一个坏号。** 沿用上段集中的单位向量 \(v\)，取 \(h=2^n,\ r=1,\ N=T=n^3,\ c=(\log 2)/n^2\)，
\[
 W_s=I_{\rm op}+(e^{cs}-1)vv^*,\qquad
 d_j=W_1(j,j)=1+(e^c-1)v_j^2 .
\]
每个正时长的核都逐点严格正。CL1 成立，\(L=\log(h/T^2)\to\infty\)，且 \(Z_T=2h-1\)。端片相同就报原号，端片不同一律报 1。对 \(j>1\)，\(4r\) 圆上有 \(Z_4p_j=d_j W_3(j,j)\)，故 \(hp_j=1+O(c/h)\)，由归一知 \(hp_1=1+O(c)\)。两片相距 \(0<s<4\) 时，异态概率为
\[
 \frac{(e^{cs}-1)(e^{c(4-s)}-1)}{Z_4}
                  \Big(1-\sum_j v_j^4\Big)=O(c^2/h^2).
\]
这给出短圆上任意两次读号的错配上端。对 \(j>1\)，\(H_j\) 只有一个对角元 \(d_j\)，而 \(H_1\) 除对角元 \(d_1\) 外的平方和为 \(O(c^2/h)\)。由 \(q_1\ge d_1^4\) 可直接核对 CP42。

因 \(N(d_1-1)\sim\log h\)，\(\sigma_1\ge d_1\) 使 1 成为坏号。其余号均好，因 \(N(d_j-1)=O((\log h)/h^2)\)。故
\[
 \Pr_T(\mathcal P)=\frac{\sum_{j>1}d_j^N}{2h-1}\to\tfrac12,
 \qquad
 \Pr_T\{X_0=\cdots=X_{N-1}=1\}
       =\frac{d_1^N}{2h-1}\to\tfrac12 .
\]
末步用 \(d_1=e^c[1-(1-e^{-c})/h]\) 及 \(Nc=\log h\)。第二个事件包含于 \(\mathcal P^c\)，在该分支上的条件概率趋一。此时任一窗口的内部换号接点数为零，\(M(U)\) 却等于段数。因而仅凭这些时间核输入，CL10 不能给单独换号次数的同样下尾界。

**两种速率与同一个原号。** 取 \(m\to\infty,\ h=m^2\)，将 \(h\) 个状态分成 \(m\) 组，各 \(m\) 个。组内平均投影为 \(P_b\)，全体平均为 \(P_0\)。置
\[
 \begin{split}
 d=m^{-1/2},\quad b=-d(m+1)/(2m^2),\qquad
 W_v=e^{bv}\{I_{\rm op}+
            (e^{dv/2}-1)P_b+(e^{dv}-e^{dv/2})P_0\}.
 \end{split}                                                     \tag{CL36}
\]
各正时长严格正。三批指数 \(b,b+d/2,b+d\) 的重数为 \(h-m,m-1,1\)。和零，平方和有界，故 CL1 成立。\(T=2\log(m)/d=o(\sqrt h)\)，
\(Z_T=e^{bT}(3h-2m)\)。两批正指数的高权各趋一半，\(q=\pi\) 均匀，普通单片可直接用原号。固定时长 TV 趋零。取 \(t=\log4/d\)，两条速率的同号概率分别趋 \(1/2,1/4\)。CL30 给两段各长 \(t\) 都同号的概率趋 \(5/32\)，若每段重抽速率会错成 \(9/64\)。

本例也可直接看 CL26 的名单。高态有号补弧算子为
\[
       A_t=\beta_{\rm top} e^{-t(b+d)}P_0+
           \frac{\beta_{\rm mid} e^{-t(b+d/2)}}{m-1}(P_b-P_0),
\]
其中 \(\beta_{\rm mid}\) 是整批中间根的总权，矩阵元按全部根求和后取得。给首号，名单取同组除它自身的 \(m-1\) 个状态。按 \(\sum_{x,y\ {\rm 同组异号}} W_t(x,y)A_t(x,y)\) 直接求和得
\[
 m^2(m-1)\left(\frac1m+\frac2{m^2}\right)
     \left(\frac{\beta_{\rm top}}{4m^2}
                        +\frac{\beta_{\rm mid}}{2m^2}\right)
       \longrightarrow 3/8 .
\]
这里 \(m\asymp h/t^2\)。故在此时间核类内，CL26 的小量阶不能统一加到同阶常数。中间带的 \(P_b-P_0\) 单独有负矩阵元，不能先把它称作正路径律。中间插入另一个号的乘法投影时，\(P_0\,1_{C_j}(P_b-P_0)\) 也通常非零。

### 9.2　三类物理控制与待付量

1. 紧 \(U(1)\) 和三色 Maxwell 的正时间转移保留几何上的自由纵模。\(2\pi/x\) 乘 \(Y\) 在 \(x=Y\) 时为 \(2\pi\)，\(Y\) 固定先取 \(x\to\infty\) 则趋零。固定旁观宽和四边同比放大不能互换。真实紧圆群的磁分量检验见 [G §9](../physical-group120/README.md)。本稿没有给这些理论补上普通 S1 与发散 CL1 的合取。
2. Banks–Zaks 或热边界 \(\mathcal N=4\) 的共形控制，若正紧形状等比放大时热表有界，就不在 \(h\to\infty\) 的前提内。物质表、中心和正性都应另验。
3. 固定 \(Z=Z_c\) 的三维 Ising 解禁闭临界盒，第四边没有按本层单位留在正紧窗，不能从这里推出一致短程混合。以上量词同 [CP §12](../physical-compression129/README.md)。

本稿的正向接口是 CL10 的原网格计数、CL19 的单片共同质量、CL26–27 的换号名单和条件熵，以及有 CL23 时 CL30、CL35 的联合律。若要单靠固定时长排掉某一高态分支，仍须在**原 Wilson** 上给出单片稀有集集中、换号后低条件熵、或其它与这些必要条件矛盾的输入。CL23 也没有从正核或热迹自动得到。若额外热权无正比例下端，CL6、CL7 仍是绝对误差，不能除以消失的 \(\Pr(\mathcal P^c)\)。没有证明 S1、无发散平台、有限纵长单尺度 32 初值、指定相正隙或四维质量隙。仅用同一历史的已有输入与本稿推导，没有加入外部数值或更换减法。

## 10　复算

在项目根执行

    python3 -I -B math_tools/handoffs/2026-12-15/physical-cold130/check.py

只用 Python 标准库，不联网，不写文件。脚本将逐历史枚举同块事件和算子展开作比较，核对坏块互斥分解、异号接点、不同谱带的交叉项、带内桥、单片模拟、换号和名单。有限表按整数、有理数和注明的浮点误差分别处理。共 308,517 项检查及枚举记录，含 26,244 条 CL10c 闭路、39,816 条 CL35 三片记录、6,561 项外部固定时的桥恒等式。另验先分平台后真桥可改变的反例。CL36 取 \(m=2^k\) 时，脚本用 \(k\) 个时距 \(t\) 的观测点全同作平台近似。可选 \(r=t/\lceil\sqrt m\rceil\) 的细网，保持 \(r\) 在正紧窗。细网全同包含于粗网全同，后者未归一权除以 \(he^{bT}\) 为 \((1+1/m+2/h)^k\to1\)，细网对应量也趋一，由 CL36 的对角元直接乘幂即得。这个粗网只作有限率的对照。脚本检验有限恒等式、上端和反例，不证明原限序中的紧性、CL1、上游标签或任一物理分支的实际存在性。
