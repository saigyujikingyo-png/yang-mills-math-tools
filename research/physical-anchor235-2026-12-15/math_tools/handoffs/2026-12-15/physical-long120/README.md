# 第 120 轮　长盒中的横带可分别平移

## 1　结论及量词

保留 [#116 普通 S1](../physical-spectra116/RECORDS.md) 的全尾假设和 [#107 (3)](../../2026-12-14/physical-mark107/README.md) 的同一张 Wilson 实表、完整 Gauss 空间、原群与表示、整数重数、真实平移、共同四体积减法及原相接口。写
\[
 u=u_n=2^n u_0,\qquad X=X_n\to\infty,\qquad L=\log X .
\]
在这一层选择横向基本长度 \(v=w u\) 与纵长 \(T u=\tau v\)。规定
\[
 \begin{gathered}
 w\ge1,\quad \tau=T/w\ge1,\qquad
 \beta(w)=v^4P(\infty,v,v,v),\qquad
 \tau\beta(w)=T w^3 u^4P(\infty,wu,wu,wu),\\
 (t,x,y,z)=v(\tau,A,B,C),\qquad 1\le A,B,C\le C_0,\quad
 p=BC\,\tau\beta(w),\qquad
 m_*=n+\lfloor\log_2 w\rfloor,\qquad h=h_{m_*}.
 \end{gathered}                                                     \tag{L1}
\]
\(h_m\) 是 #107 的公共热迹主项。因此 \(h=X+O(1+\log w)\)。下文 \(K\) 表示只依赖固定上界及 \(C_0\) 的常数。按原历史，在每一有限物理前缀先加细、后扩外盒，最后才沿物理层放大。允许每层重新选择 \(T,w\) 和带，以下上端对原先后上极限成立。

**横向 \(x\) 的结论。** 在 \(x\) 圆上留 \(k\) 条闭带 \(Y_1,\ldots,Y_k\)，每条带保留另外三轴的**全部原场**。每处空弧长 \(d_i v\)，要求 \(d_i\ge1\)。带本身可以只是一张片。记 \(\mu=\mathcal L(Y_1,\ldots,Y_k)\)。分别沿其余三轴作任意真实格平移 \(a_i\)，\(r\) 为相邻带的位移不同的接缝数，按循环保序计。则
\[
 \boxed{\quad
  {\rm TV}\left(\mu,\mathcal L(a_1Y_1,\ldots,a_kY_k)\right)
       \ \le\ \min\left(1,\ \frac{K r(1+\tau^2)}{h}
                           \exp[(A+1)p]\right).
 \quad}                                                           \tag{L2}
\]
\(r=0\) 时右侧为零。换用 \(y,z\) 作时间，只需置换 \(A,B,C\)。若
\[
 \log w=o(L),\qquad \log(1+\tau)=o(L),\qquad
                      \tau\beta(w)=o(L),                         \tag{L3}
\]
则 L2 为 \(r X^{-1+o(1)}\)。特别适用以下两列。

* \(w=1,\ A=B=C=16,\ b_n=u^4P(\infty,u,u,u)\to0\)。可取 \(T=L g_n\)，其中 \(g_n\to\infty\) 可任意缓慢，满足 \(g_n b_n\to0,\ \log g_n=o(L)\)。若按 [#118 C24–C26](../physical-cross118/README.md) 从近零堆积选列，须保留该处由形状比较到本单位立方首压强的步骤。
* \(1\le w\le e^{o(L)}\)，\(T=\lambda L\) 且 \(\lambda>0\) 固定，\(\tau\to\infty,\ \tau\beta(w)=o(L)\)。允许 \(\lambda\) 和 \(T\) 再变化，按 L2 的明式付费。只知 \(\tau\beta(w)=o(L)\) 时仍保留 \(1+\tau^2\) 因子。

L2 直接给 [#119 G1、G3](../physical-grid119/GRID.md) 中横向超平面的操作。它**不需要**在横向长空间上先构造标签。平移保持的是联合律，未断言原来的几条带本身已经独立。§3 给出条件独立的精确内容。§4 以后另论需要标签时怎样避免算子范数逐轮累乘。

## 2　只在空弧上计算费用

### 2.1　有限格的一行估计

以 \(x\) 作时间，长度以 \(v\) 为单位。\(W_s\) 为共同减法下同一格的正热转移，\(Z_x(s)=\operatorname{Tr}W_s\)。只对真实整步使用核逐点非负。记 \(G\) 为三个切向的全格平移群，\(U_a\) 为片上的相应保测作用，\(E=|G|^{-1}\sum_{a\in G} U_a\)。\(E\) 是正交投影，所有 \(U_a\) 均与 \(W_s\) 交换。置
\[
  M_x(s)=\operatorname{Tr}[(1-E)W_s].
\]
对 \(D\) 为迹类核、\(V\) 为逐点非负的有界算子核，有
\[
              \int |D(\xi,\zeta)| V(\zeta,\xi)\,d\xi\,d\zeta
                     \le \|D\|_{\rm tr}\,\|V\|_{\rm op}.          \tag{L4}
\]
用奇异值展开，对每个单位向量对取绝对值后再用算子范数即可。这里用到的核皆为有限原格上的 Hilbert–Schmidt 核。对 \(U_a\) 有
\(\|(1-U_a)W_d\|_{\rm tr}\le 2M_x(d)\)，因为 \(1-U_a\) 消掉 \(E\) 的像。

原闭带内逐跳保留全部时间键和两端片，空弧按原作用积掉后留下 \(W_{d_i}\)。各切口只计一次公共片的 Haar，每一侧承担半个磁面权。整带平移不改带内权和底测度，在空弧上只插入相对平移。将这些缝逐个消去。每步对改动的缝取绝对值，其余正权全积掉，补弧核恰为 \(U_\sigma W_{A-d_i}\)，其中 \(\sigma\) 是其余缝的净移。它逐点非负，算子范数与 \(W_{A-d_i}\) 相同。两个端点律共用原归一 \(Z_x(A)\)，中间乘积无需归一。由 L4 和 TV 的二分之一，
\[
 \boxed{\quad {\rm TV}\le
            \frac{\sum_{i:a_i\ne a_{i+1}}
               M_x(d_i)\,\|W_{A-d_i}\|_{\rm op}}{Z_x(A)} .\quad}   \tag{L5}
\]
相邻下标循环。只有一条带时共同平移严格保律。L5 在有限格上精确有效，对超出 L1 的形状也可直接使用右边。换用首根归零或任一共同标量平移，分子分母同乘一个数。

### 2.2　换轴控制三个时间值

按 L1，\(v/u_{m_*}\in[1,2)\)。把纵边当作时间，固定 \(s\in[1,\max(2,C_0)]\)，令 \(F_s(l)\) 是空间 \(v(s,B,C)\)、时间 \(lv\) 的共同减法迹。由 #107 (3) 的紧盒上端和凸割线，
\[
 |F_s(1)-h|+|F_s'(1)|+F_s''(1)\le K,\qquad
                      \lambda_{\max}(F_s)\le sBC\,\beta(w).
\]
末项用压强逐轴非增，首指数按每单位 \(v\) 计。对 \(l\ge1\)，逐根有
\(0\le F_s''(l)\le e^{(l-1)sBC\beta(w)} F_s''(1)\)。故真实换轴给
\[
 \begin{split}
 Z_x(s)&=F_s(\tau),\\
 h-K(1+\tau)&\le Z_x(s)\le h+K(1+\tau^2)e^{sp},\\
 0\le a_x&=v^4\tau BC P(\infty,\tau v,Bv,Cv)\le p,\qquad
                          \|W_l\|_{\rm op}=e^{l a_x}.
 \end{split}                                                       \tag{L6}
\]
同样的估计可用在任一固定更宽的 \(s\ge1\) 紧段。末行是实表首根，有限格先按相应首根计算。若只用实表的迹，也可用
\(\|W_l\|_{\rm op}\le Z_x(q)^{l/q}\) 对每个固定整数 \(q\) 先取原上极限，再令 \(q\to\infty\)。这样不需假设逐格的首压强上端。

### 2.3　一格亏量只在固定物理前缀消去

在有限格取 \(R=W_{1/2}\)。沿任一切向轴取真正的一格平移 \(U\)，阶为 \(q\)。用 [#119 S1 的有限群式](../physical-slope119/README.md)（该式与普通 S1 分开），
\[
 \begin{split}
 \operatorname{Tr}[(1-E_U)W_1]
   &\le K\left[Z_x(1)-2Z_x(3/2)+Z_x(2)
                           +\sqrt{Z_x(1)D_U}\right],\\
 D_U&=Z_x(1)-\Re\operatorname{Tr}(W_1 U),\qquad
 E_U=q^{-1}\sum_{j=0}^{q-1}U^j .
 \end{split}                                                       \tag{L7}
\]
该式只用 [#103 T8](../../2026-12-14/physical-flataudit103/TRIANGLE.md) 的有限格正核结论。具体地，取 \(N=\lfloor(q-1)/2\rfloor\) 的 Fejér 权 \(c_j=(1-|j|/(N+1))_+\)，按最小绝对值代表。丢掉的权 \(1-c_j^2\le K\sqrt{1-\cos(2\pi j/q)}\)，Cauchy 付 \(\sqrt{Z_x(1)D_U}\)。T8 中带权的非零和记作 \(s_0\)，用 \(K\sqrt{s_0}\|R^2-R\|_{\rm HS}\le s_0/2+K^2\|R^2-R\|_{\rm HS}^2/2\) 即得 L7。阶至多二直接用丢掉的权。

由 [#87 (17)](../../2026-12-13/physical-shift87/ALIAS.md) 和 [READOUT](../../2026-12-13/physical-shift87/READOUT.md)，**每个固定物理前缀**的 \(D_U\) 在原先后限趋零。纵边在此前缀中有限，固定层的迹也有限。这里没有把消混叠的常数当作对 \(\tau\to\infty\) 一致。先按 L7 过原限，三个方向取并，以 L6 得
\[
 M_x(1)\le K(1+\tau^2)e^{2p},\qquad
       M_x(d)\le e^{(d-1)p}M_x(1)\quad(d\ge1) .                   \tag{L8}
\]
这些写法均指原上极限，第二步可先在格上用首根，再按 L6 取限。现在 L5 每道缝只多乘 \(e^{(A-d)p}\)。若 \(K(1+\tau)\le h/2\)，L6 给分母至少 \(h/2\)。否则放大 L2 的常数后用 TV 至多一。至此 L2 得证。

**整格对齐。** 每个有限物理前缀可使 \(v\) 对应的步数为偶数，横向 \(1,3/2,2\) 三次读数与全部既定格网共用同一空间。若有整除要求，按有限个实际分母的共同偶倍数逼近各周期格数。格距仍由原历史给出。缝始终是原格上的整步平移。在不恰好整除的规格上，可先取逼近 \(v\) 的偶步长度作为 L7 的单位，并把待留空弧取不短于此单位的格步数。若空弧恰为下端，沿原网格对齐或取略短的偶步作单位，实际割线的三个形状趋于同一目标。带、空弧和余段的整数长度一并安排，最后一段用总步数扣出。只需对这些形状和控制首根的有限辅助时间作原限。不要求不同物理层的横向配置空间或同一类号相互识别。

## 3　精确独立的内容及按尺度求和

### 3.1　给定各带自身的平移轨道

在同一实际格对 \(\mu\) 的各条带分别施行独立均匀格平移，所得律为 \(\bar\mu\)。记 \(\mathcal O_i=G Y_i\)，轨道是有限集合。可用固定 Borel 编序取每个轨道的代表，不需要作用自由。若 \(\Delta\) 是 L2 对 \(r=k\) 的上端，则
\[
 \boxed{\quad E_{\mathcal O}\,{\rm TV}\left(
    \mathcal L(Y_1,\ldots,Y_k\mid\mathcal O),\
                \bigotimes_i {\rm Unif}(\mathcal O_i)\right)
      ={\rm TV}(\mu,\bar\mu)\le\Delta .\quad}                       \tag{L9}
\]
因为 \(\mu,\bar\mu\) 的整套轨道边缘相同，后者在每份轨道上恰为均匀乘积。由此，即使看过**全部带的轨道**再各选平移，或在轨道乘积内施行保持均匀的任一置换，合计 TV 也至多 \(2\Delta\)。同一轴、同一份纤维划分内的任意复合仍是这样的置换。若更换轴或划分，则逐步用三角不等式在原律上付费。若只想对 \(k'\) 条带自适应，可以仅让这些带的群分别作用，把其余带本身全部保留在条件中。此时相对缝数至多 \(2k'\)。未给这些带的轨道形状之间作独立假设。

取固定有限子群也成立。例若轨道乘积至多有 \(N\) 种位置，且 \(\Delta\le1/2\)，则平均条件熵距轨道上最大熵至多 \(h_2(\Delta)+\Delta\log N\)，由逐轨道最优耦合和错位位的熵界即得。取全格群时 \(N\) 可随格距发散，L9 本身无此维数因子。

### 3.2　不设横向倍率上端

L1 改为 \(\tau,A,B,C\) 全部只要求至少一。设 \(V=\tau ABC\)。用同一 \(v,\beta(w),h\)，L2 改为
\[
 \boxed{\quad
 {\rm TV}\ \le\ \min\left(1,\frac{K r V^2}{h}
                   \exp[(1+1/A)V\beta(w)]\right).
 \quad}                                                          \tag{L10}
\]
此处常数不依赖四个倍率。因而只需 \(\log V=o(L)\)、\(V\beta(w)=o(L)\)、\(\log w=o(L)\) 仍有每道缝 \(X^{-1+o(1)}\)。若不要求次幂精度，也可使用 L10 的任意趋零区间。

先证逐边外推。设 \(F(t)=\sum_i e^{t\lambda_i}\)，\(\lambda_i\le c,\ c\ge0\)。在 \(t\ge2\) 有
\[
 |F(t)-h|\le K t^2 e^{(t-2)c}
                 \sum_{s=1,3/2,2}|F(s)-h| .                       \tag{L11}
\]
令 \(l=t-2\)。从 \(F(t)\) 扣 \(F(2)+2l(F(2)-F(3/2))\)，逐根余项为
\[
 e^{2\lambda}\left[e^{l\lambda}-1-2l(1-e^{-\lambda/2})\right].
\]
方括号非负，且至多 \(K t^2 e^{lc}(1-e^{-\lambda/2})^2\)。在 \(|\lambda|\le1\) 作二阶 Taylor，常数、一次项同消。在 \(\lambda>1\) 用分母远离零，在 \(\lambda<-1\) 用 \(e^{l\lambda}\le1\)。余项求和由 \(F(2)-2F(3/2)+F(1)\) 控制，即得 L11。

在四边均介于一与二之间时，用 #107 (3)。若某边 \(t>2\)，取它作时间，首指数至多 \(c=(V/t)\beta(w)\)。对其余超长边数归纳，在 L11 右方三个盒用
\(K (2V/t)^2\exp[2(V/t)\beta(w)]\)。外推后
\[
               |Z_x(A)-h|\le K V^2 e^{V\beta(w)} .                \tag{L12}
\]
每次外推只看有限形状，深度至多四。L7 三个盒有体积至多 \(2\tau BC\)，故
\(M_x(1)\le K(\tau BC)^2 e^{2p}\)。再如 L8、L5 付 \(e^{(A-1)p}\)。若 L12 不能保证分母至少 \(h/2\)，直接用一，即得 L10。横轴倍率小于一时，只有在所需空弧及各边都仍至少为一个新基准长度的前提下才可相应减小 \(w\) 并重算 \(\beta(w)\)。

### 3.3　二进尺度的两种求和

对每层预先给定有限个 \(w_j=2^j w_0\)，\(j\ge0\)。只要 \(\log w_j=o(L)\) 一致成立，各自 \(h\) 都可用 \(X\) 的固定倍数下控。写 \(r_j\) 为该尺度所用的相对缝总数。若作各尺度的轨道内自适应操作，改用 L9 的受动带数并加固定倍。以下都是总费用上端。

* **同一物理盒。** 各尺度均要求全部边及所用空弧至少为 \(w_j u\)。有 \(V_j=2^{-4j}V_0\)，且 \(V_j\beta(w_j)\) 恰为固定四体积乘基准立方的首压强，随 \(j\) 非增。L10 给
\[
             \frac{K V_0^2 e^{2V_0\beta(w_0)}}{X}
                        \sum_j r_j 2^{-8j}.                       \tag{L13}
\]
不按尺度数重复支付最大一项。若 \(r_j\le R 2^{\alpha j},\ \alpha<8\)，末和至多 \(K_\alpha R\)。
* **横边跟随尺度。** 纵长 \(T u\) 固定，横边各介于 \(w_j u\) 与 \(C_0 w_j u\)。记 \(\tau_j=T/w_j\ge1\)。L2 给
\[
       \frac{K \tau_0^2}{X}
            \sum_j r_j 2^{-2j}
                \exp[(A_j+1)B_j C_j\,\tau_j\beta(w_j)] .          \tag{L14}
\]
这里 \(\tau_j\beta(w_j)\) 未必非增。若其上确界为 \(o(L)\)，且 \(\log\tau_0=o(L)\)，可提出共同 \(X^{-1+o(1)}\)。末和可容许缝数增长幂小于二。

对不同物理盒，L14 只求各自误差之和。若要通过这些误差比较不同盒的联合变量，还须另有同场实现或合法的比较链。L13 在同一盒中可直接用于可测置换的复合，但要确保每一次都是当前所报资料上的共同变换，不能在未观测的空弧上擅自改场。

## 4　可选的横向标签版本

以下补充给需要横向**类号**、完整条件独立或较短带的场合。使用 L10 的形状，假定
\[
        A\ge2,\qquad \log w+\log(1+V)+V\beta(w)=o(L).
\]
设 \(s=1/2\)，时长按 \(v\) 计。选择一个交换对称的端片函数 \(a\)，记 \(A_t=a(X_t,X_{t+s})\)。它对两端**各自**的全体切向格平移以及规变均不变。可取 \(m\) 个类，\(|m-X|\le X^{o(1)}\)，各类概率 \(p_j\) 满足
\[
 \boxed{\quad
   \sup_{t,t'}\Pr(A_t\ne A_{t'})\le X^{-1+o(1)},\qquad
   \max_j|mp_j-1|=o(1),\qquad
   \chi^2(p\Vert{\rm Unif}_m)\le X^{-1+o(1)} .
 \quad}                                                           \tag{L15}
\]
这只在同一几何、同一有限格内选取字母。取 \(k\ge2\) 条相隔至少一的横带，**每条都可短至单片**。记 \(A_i\) 为各带右端和向前再走 \(s\) 的那张片所读标签，\(A_*=A_1\)。若带宽至少 \(s\)，也可改用带内起点和距它 \(s\) 的片，因 L15 只多付一次错配。则
\[
 \boxed{\quad
 \left\|\mathcal L(A_*,Y_1,\ldots,Y_k)-
      \sum_j p_j\delta_j\otimes\bigotimes_i \mathcal L(Y_i\mid A_i=j)
            \right\|_{\rm TV}
                       \le k X^{-1+o(1)} .
 \quad}                                                           \tag{L16}
\]
同一宽度的各带用相同的平移条件律。带宽不足 \(s\) 时，条件标签仍向空弧内多取一张片，L16 没有主张只读单片就能恢复类号。§5 将证明 L16。L15–L16 的条件比 L2 多用真实正的短时核和连续构形空间上的可测划分。若只需分别平移横带，到 L5 即可。

**显式误差。** 在 L15–L16 中，所有 \(X^{-1+o(1)}\) 均可换成
\[
           \epsilon=\frac{K(1+L)^{K}(1+V)^K e^{K V\beta(w)}}{X},
        \qquad
        \log(2+X\epsilon)
            \le K'\big[\log(2+L)+\log(1+V)+V\beta(w)\big] .
\]
同时 \(|m-X|\le X\epsilon\)，也可把 \(m\) 指定成 \(\lfloor X\rfloor\)。常数只使用上游的紧盒上端和绝对常数，**不依赖** \(V\beta(w)/L\) 趋零的快慢。核心是 §4.3 把每轮所有候选门槛放在一个向量中付费，再给每个候选挑费用最低的一个。若每轮只给两道固定门槛，不能由该论证得到上式。

### 4.1　基础误差与正核

以下引用 [#119 W1–W21](../physical-wide119/README.md) 的有限格框架，列出增长形状须更改的全部估计。设
\[
 H=A+8,\qquad
 \mathcal K=K(1+\log w)(1+V)^{K}e^{K V\beta(w)}=X^{o(1)} .
\]
可在迭代开始前一次取足够大的固定 \(K\)。后文写 \(O(\mathcal K)\) 的项是只依赖形状和谱的基础误差，有限次的固定幂、固定倍指数或多项式可在此预留。迭代中另用 \(C_1,C_2,\ldots\) 表示与形状、层和字母数都无关的常数，不允许按轮次增大 \(\mathcal K\)。

记 \(e^{t\lambda_i}\) 为 \(W_t\) 的热根，正时零根置 \(\lambda=-\infty\)。取
\[
  P=E\mathbf 1_{\{|\lambda|\le H^{-1}\}},\qquad
  m=\operatorname{rank}P .
\]
同时考虑 \(W_t\) 和 \(\widehat W_t=E W_t\) 两套核。后者在每个正整步仍是逐点非负的自伴正半定半群，且对两端分别平移不变。它的额外零根按零根处理。用 \(W_t^\circ\) 表示任一套，\(Z^\circ(t)\) 为其迹。以下估计对两套都成立。
\[
 \begin{aligned}
 |Z^\circ(t)-h|&\le\mathcal K &&(1\le t\le 2H),\\
 |m-X|+ H^2\sum_{i\in P}\lambda_i^2
        +H\left|\sum_{i\in P}\lambda_i\right|&\le\mathcal K,\\
 \|W_t^\circ-P\|_{\rm HS}^2+
               |\operatorname{Tr}P(W_t^\circ-P)|&\le\mathcal K
                                                      &&(1/2\le t\le H).
 \end{aligned}                                                      \tag{L17}
\]
事实上 L12 给第一行的原核上端。要在充分晚的原格让估计对全部实际时长同时成立，只需在 \(1,3/2,2,2H\) 先取上端。两端弦给全段的上界，前两条割线分别向外延拓给下界，所多的 \(H\) 因子可预留。用 L7 三时迹可知
\[
 \sum_{\lambda_i<-1}e^{\lambda_i}+
   \#\{i\notin P:\lambda_i\ge-1\}
      +H^2\sum_{i\in P}\lambda_i^2
         \le K(1+V)^{K} e^{K V\beta(w)} .
\]
这是因为三点二差是 \(\sum e^{\lambda_i}(1-e^{\lambda_i/2})^2\)，另用 L8 扣动量。逐格取 \(c=p+H^{-1}\) 作首指数上界，足够细的格可由 L6 的长时迹论证取得。故上面被删去的有限根各自的热权至多 \(e^{2Hc}\)。乘进基础误差后包括投影核的第一行。由 \(Z^\circ(2)-Z^\circ(1)\) 求窗内一次和，再由 \(Z^\circ(1)\) 数根，最后一行逐根 Taylor 即得。这里没有使用 \(Z^\circ(1/2)\) 的上端。

对任意满足 \(|f(x,y)|\le1\) 的向量读数，令 \(U=W_s^\circ,\ G_i=U\circ f_i,\ F_f=\sum_i G_i^2\)，要求核自伴，即 \(f(x,y)=f(y,x)\)。下文 \(\circ\) 在核之间表示逐点乘法。总有
\[
 \|F_f\|_{\rm op}\le\|U\|_{\rm op}^2\le e^{2sc},\qquad
              |F_f(x,y)|\le(U^2)(x,y).
\]
第一式对每个向量用逐点三角不等式，第二式在复合积分中用内积绝对值至多一。对所有指标对之和，若至少一个谱端落入上面删去的 \(\lambda\ge-1\) 的根，\(\sum_{i,a,b}|(G_i)_{ab}|^2\) 在这些项上至多为两倍删根数乘 \(e^{2sc}\)。本文只在这种**加项**上乘固定次 \(e^{Hc}\)，其总费用预留在 \(\mathcal K\) 内。

### 4.2　不按轮次支付大算子范数

对周长 \(D\in[A,A+2]\) 或 \(D=3s\)，在相应核的圆律上记
\[
 \mathcal E_D(f)=\tfrac12 Z^\circ(D)E_D|f(X_0,X_s)-f(X_s,X_{2s})|^2,
 \qquad
 \mathcal R(f)=\operatorname{Tr}((1-P)F_f).
\]
若 \(|f|=1\) 逐点成立，则
\[
 \boxed{\quad
   \mathcal K+\mathcal E_D(f)\asymp\mathcal K+\mathcal R(f).
 \quad}                                                           \tag{L18}
\]
确实 \(\operatorname{Tr} F_f=Z^\circ(2s)\)，且
\(\operatorname{Tr} F_f^2\le Z^\circ(4s)\)。故
\[
 \|F_f-P\|_{\rm HS}^2\le C(\mathcal K+\mathcal R(f)).
\]
令 \(J=W_{D-2s}^\circ\)。由
\(\mathcal E_D(f)=Z^\circ(D)-\operatorname{Tr}(J F_f)\)，与
\(\mathcal R(f)=Z^\circ(2s)-\operatorname{Tr}(P F_f)\)
相减。先在 \(F_f\) 上拆出 \(P\)，用 L17，余项至多
\(C\sqrt{\mathcal K(\mathcal K+\mathcal R(f))}\)。吸收一半 \(\mathcal R\) 即得 L18，\(D=3s\) 时 \(J=U\) 也在 L17 内。

另有一条对单位球内的软读数足够的估计。设有自伴 \(J_i\) 满足
\[
   J_i= P J_i P,\qquad \sum_i J_i^2\preceq I,\qquad
              \sum_i\|G_i-J_i\|_{\rm HS}^2\le B_0 .
\]
则
\[
             \mathcal E_A(f)\le C(\mathcal K+B_0).                 \tag{L19}
\]
这里 \(\mathcal R(f)\le B_0\)，且在 \(P\) 内
\[
    \sum_{a\in P} H^2\lambda_a^2 (F_f)_{aa}
              \le 2H^2\sum_{a\in P}\lambda_a^2+2B_0 .
\]
用 [W8](../physical-wide119/README.md)，记
\(J=W_{A-2s}^\circ,\ V_1=UJ,\ D_1=V_1-U,\ B_1=W_{A-3s}^\circ,\ F'=\sum G_i B_1 G_i\)。得
\[
 \begin{split}
 \mathcal E_A(f)
  &=\langle D_1,U\circ|f|^2-F'\rangle_{\rm HS}
      +\operatorname{Tr}D_1(F'-F_f)
      +\operatorname{Tr}[(1-U)(1-J)F_f] .
 \end{split}
\]
首项按真四弧条件 Jensen 和 W7 至多为
\(C\sqrt{\mathcal K(\mathcal K+\mathcal E_A(f))}\)。中项绝对值至多
\(\sum_{i,a,b}|(D_1)_a|\,|(B_1)_b-1|\,|(G_i)_{ab}|^2\)。
有被删的 \(\lambda\ge-1\) 根时按 §4.1 付 \(\mathcal K\)。否则有 \(\lambda<-1\) 根时两因子有共同常数上端，按 \(\mathcal R\) 付费。在 \(P\) 内逐对使用 \(C H^2(\lambda_a^2+\lambda_b^2)\) 和上面的加权迹。末项逐根同样计。吸收首项即证 L19。

还需乘法误差。对单位球值的 \(f,g\)，\(G_i=U\circ f_i,\ D_j=U\circ g_j\)，有
\[
 \sum_{ij}\|G_iD_j-U\circ(f_i g_j)\|_{\rm HS}^2
                \le C(\mathcal K+\mathcal E_A(f)+\mathcal E_A(g)).
                                                                    \tag{L20}
\]
先令两向量逐点模为一。展开左边，两平方项之和为
\(\operatorname{Tr}(F_f F_g)+Z^\circ(2s)\le Z^\circ(4s)+Z^\circ(2s)\)。
交叉内积是在长 \(3s\) 圆上对
\(\langle f(x,z),f(x,y)\rangle\langle g(z,y),g(x,y)\rangle\)
的未归一积分。因 \(ab\ge a+b-1\) 对 \(a,b\le1\) 成立，该内积至少为
\(Z^\circ(3s)-\mathcal E_{3s}(f)-\mathcal E_{3s}(g)\)。由 L17–L18 即得结论。对一般单位球向量，先作利普希茨嵌入
\(f\mapsto(f/2,\sqrt{1-|f|^2/4})\)，\(g\) 同理，再只留原坐标项。这样 L20 的常数不含 \(e^{Hc}\)。

### 4.3　分组和余秩

现在先在 \(\widehat W\) 上迭代。参照 [#119 W9–W20](../physical-wide119/README.md)，硬标签 \(\ell\) 包含零类，\(H_i=U\circ\mathbf1_{\ell=i}\)，令
\(\mathcal B=\mathcal K+\mathcal E_A(e_\ell)\)，其中 \(e_\ell\) 为独热向量。L18 和 L20 给
\[
 \sum_i\|H_i(1-P)\|_{\rm HS}^2+
 \sum_{ij}\|H_iH_j-\delta_{ij}H_i\|_{\rm HS}^2+
           \|\textstyle\sum_i H_i^2-P\|_{\rm HS}^2\le C\mathcal B .
                                                                    \tag{L21}
\]

**秩与截断。** 取 \(B_i=\mathbf1_{(1/2,\infty)}(H_i)\)。如 W11，
\[
 \sum_i\|H_i-B_i\|_{\rm HS}^2+
 \sum_{i\ne j}\operatorname{Tr}B_iB_j+
 \sum_i\operatorname{Tr}(1-P)B_i\le C\mathcal B.
\]
逐根用 \(|x-1_{x>1/2}|\le2|x-x^2|\)，交叉和用 \(B_i\preceq4H_i^2\)。展开 \(\|P-\sum B_i\|_{\rm HS}^2\ge0\) 得总秩上端 \(m+C\mathcal B\)。下端另证以免支付大范数。记 \(D\) 为所有 \(B_i\) 像所张的正交投影，\(F=\sum H_i^2\)。有 \(\operatorname{Tr}(1-D)F\le C\mathcal B\)。对 \(F\) 的特征值 \(t\le2\) 用 \(t^2\le2t\)，在 \(t>2\) 上 \(\sum t^2\le4\|F-P\|_{\rm HS}^2\)。所以
\[
 m-\sum_i\operatorname{rank}B_i
       \le\|(1-D)P\|_{\rm HS}^2\le C\mathcal B .
\]
另取 \(R=\mathbf1_{(1/2,\infty)}(P H_0 P)\le P\)，\(r=\operatorname{rank}R\)。它在所有正交投影中最小化到 \(P H_0 P\) 的 Hilbert–Schmidt 距离，故用 \(B_0\) 作竞争者和 L21 得
\[
       \|H_0-R\|_{\rm HS}^2\le C\mathcal B,\qquad
       r\le4\|H_0\|_{\rm HS}^2.                                   \tag{L22}
\]
第一轮 \(H_0=U\) 也可直接取 \(R=P\)。

**几何余项。** 设
\[
 D_0=D_*(1+c),\qquad \kappa=1/D_*,\qquad
  N_0=e^{D_0}\mathcal K.
\]
其中 \(D_*>1\) 是最后按绝对常数选定的充分大常数。
仍用 W13 的行夹角定义
\(\mathcal T(R)=\int |R(x,y)|^2(1-\langle h_x,h_y\rangle)\,dxdy\)，
\(h_x=R(x,\cdot)/\sqrt{R(x,x)}\)，零行略去。则
\[
    \mathcal T(R)\le C(\kappa r+N_0+e^{2sc}\mathcal B).            \tag{L23}
\]
确实取 \(R\) 上标准实高斯 \(f\)，\(|f|\) 的中心化协方差记为 \(C_R\)。[W14–W15](../physical-wide119/README.md) 给
\(\|C_R\|_{\rm op}\le1,\ \operatorname{Tr}(1-R)C_R\ge c_1\mathcal T(R)\)
和对非负 \(z\) 有 \(\langle z,C_Rz\rangle\le\||R|z\|^2\)，其中 \(|R|\) 是核逐点绝对值。在 \([1/D_0,2/D_0]\) 取真实整步 \(q\)。由 \(e^{-cq}\widehat W_q\) 是逐点非负收缩，对绝对值的能量不增，故
\[
 \operatorname{Tr}[(1-e^{-cq}\widehat W_q)C_R]
      \le E\langle f,(1-e^{-cq}\widehat W_q)f\rangle
      \le C(1+c)r/D_0 .
\]
\(P^\perp\) 内 \(\lambda\le-D_0\) 的方向亏量至少 \(1-e^{-1}\)，其余按 L17 前的估计至多 \(N_0\) 个。不需 \(q\) 处热迹上端。对 \(Q=P-R,\ H'=U-H_0\)，有
\(\|Q-H'\|_{\rm HS}^2\le C\mathcal B\) 且 \(H'\) 逐点非负。于是
\[
 \operatorname{Tr}Q C_R
   \le 2\|Q-H'\|_{\rm HS}^2+2\||R|H'\|_{\rm HS}^2
   \le C e^{2sc}\mathcal B .
\]
用了 \(\||R|-R\|_{\rm HS}\le2\|R-H_0\|_{\rm HS}\)、\(RQ=0\) 和
\(\|H'\|_{\rm op}\le e^{sc}\)。该指数只会加在余秩上，不参加下一轮的标签误差倍率。

**对完整正核作中点分组。** 如 [W16](../physical-wide119/README.md)，取 \(r\) 个单片分组的指示乘法算子 \(M_i\)，在 \(R(x,x)\,dx\) 下各重一，跨组的 \(|R|^2\) 积分至多 \(C\mathcal T(R)\)。若 \(r=0\) 则停止。定义
\[
 \begin{gathered}
 J_i=P M_i P,\qquad J_i^0=R M_i R=R J_i R,\qquad
 K_i=U M_i U,\qquad y_i=K_i/(U^2),\qquad G_i=U\circ y_i .
 \end{gathered}
\]
商按核逐点取，零分母用固定概率向量。先用**完整** \(U\) 重抽中点，得到整张表上同一向量 \(y\)。到最后硬分类时才把它限制在零类。这使 \(y\) 自身跨带的二阶费用只按基础误差支付。

\(J_i,J_i^0\) 正半定，\(\sum_i J_i=P,\ \sum_i J_i^0=R,\ \operatorname{Tr}J_i^0=1\)。记 \(G_i^0=U\circ(\mathbf1_{\ell=0} y_i)\)。有
\[
 \begin{aligned}
 \mathcal E_A(y)+e^{2sc}\sum_i\|G_i-J_i\|_{\rm HS}^2&\le C\mathcal K,\\
 \sum_i\|G_i^0-J_i^0\|_{\rm HS}^2&\le C\mathcal B .
 \end{aligned}                                                      \tag{L24}
\]
第一行由逐点概率向量得 \(\sum\|G_i-K_i\|_{\rm HS}^2\le\|U-U^2\|_{\rm HS}^2\)。又
\[
 \sum_i\|K_i-J_i\|_{\rm HS}^2
       \le2(1+\|U\|_{\rm op}^2)\|U-P\|_{\rm HS}^2 ,
\]
因为 \(M_i\) 两两正交且和为一。只在这些固定谱量上预留 \(e^{2sc}\) 的固定次幂。再用 \(\sum J_i^2\preceq I\) 和 L19 得第一行。第二行先由 L20 将 \(G_i^0\) 换成 \(H_0 G_i\)，再用第一行和 \(\|H_0\|_{\rm op}\le e^{sc}\) 换成 \(H_0 J_i\)。随后用 L22 与 \(\sum J_i^2\preceq I\) 换成 \(R J_i\)。这些平方误差合计至多 \(C\mathcal B\)。因 \(G_i^0\) 自伴，左乘 \(1-R\) 的误差也控制右乘 \(1-R\) 的误差，故可将 \(R J_i\) 再压成 \(R J_i R\)。

**多道门槛只付一次旧误差。** 取正整数 \(M\)，置 \(\delta=1/(1000M)\)。每个 \(i\) 在
\([0.80,0.84]\)、\([0.86,0.90]\) 中挑一个距 \(J_i^0\) 的谱至少 \(1/100\) 的闭区间。可行是因为 \(J_i^0\) 迹一，超过 \(1/2\) 的根至多一个。取该区间 \(M\) 等分的中点 \(q_{il}\)，\(1\le l\le M\)。令 \(\phi_{il}\) 是在距 \(q_{il}\) 至多 \(\delta\) 处为一，在距离至少 \(2\delta\) 处为零，中间线性的帽函数。对 \(\alpha=(i,l)\) 置
\[
   \Psi_\alpha=\mathbf1_{\ell=0}\phi_{il}(y_i),\qquad
   D_\alpha=U\circ\Psi_\alpha,\qquad
   \mathcal B_1=\mathcal B+M^2\mathcal K .
\]
同一分量上各帽支撑不交，且不同分量要进入帽支撑都须大于 \(1/2\)，故逐点 \(\sum_\alpha\Psi_\alpha\le\mathbf1_{\ell=0}\)。各标量坐标到其整组帽向量的利普希茨常数至多 \(\delta^{-1}\)，可沿线段逐段积分。于是
\(\mathcal E_A(\Psi)\le C\mathcal B_1\)，由 L20 只留与第 \(i\) 分量相乘的项，
\[
 \sum_{\alpha=(i,l)}
  \|D_\alpha G_i-U\circ(\Psi_\alpha y_i)\|_{\rm HS}^2
       \le C\mathcal B_1 .
\]

关键还须控制帽核在 \(R\) 外的投影。将 \(\Psi\) 按 L20 末尾办法补成单位向量 \(\Psi^+\)，令
\(F^+=F_{\Psi^+}\)，故
\(\sum D_\alpha^2\preceq4F^+\)。由 L18 有
\[
  \|F^+-P\|_{\rm HS}^2+\sum_\alpha\|D_\alpha(1-P)\|_{\rm HS}^2
                      \le C\mathcal B_1 .
\]
再取 \(Q=P-R,\ H'=U-H_0,\ B'=Q-H'\)。由于核逐点非负，
\[
 \sum_\alpha\|D_\alpha H'\|_{\rm HS}^2
       \le\|H_0 H'\|_{\rm HS}^2\le C\mathcal B .
\]
末步用 L20 于零类与其补类这两枚互斥指示函数。L20 还给
\(\|(H')^2-H'\|_{\rm HS}^2\le C\mathcal B\)，而 L22 给
\(\|B'\|_{\rm HS}^2\le C\mathcal B\)。所以 \(\operatorname{Tr}(B')^4\le C\mathcal B\)。确实将 \(H'\) 谱中绝对值大于二的部分单列，其二次和四次和均由幂等误差控制。余下部分与 \(Q\) 的差算子范数至多三，平方和已控，再用 Schatten 四范数三角不等式。现在
\[
 \sum_\alpha\|D_\alpha B'\|_{\rm HS}^2
 \le4\operatorname{Tr}(B')^2F^+
 \le4\|B'\|_{\rm HS}^2+4\|(B')^2\|_{\rm HS}\|F^+-P\|_{\rm HS}
 \le C\mathcal B_1 .
\]
综合得 \(\sum_\alpha\|D_\alpha(1-R)\|_{\rm HS}^2\le C\mathcal B_1\)。这里把 \(\|U\|_{\rm op}\) 大的代价从旧误差的倍率中去掉了。

由 L24，
\(\sum_{\alpha=(i,l)}\|D_\alpha(G_i-J_i)\|_{\rm HS}^2
 \le\|\sum D_\alpha^2\|_{\rm op}\sum_i\|G_i-J_i\|_{\rm HS}^2
 \le C\mathcal K\)。
写 \(q=q_{il}\)，逐帽有
\[
 \begin{split}
 \tfrac1{100}\|D_\alpha\|_{\rm HS}
 &\le\|D_\alpha(J_i^0-q)\|_{\rm HS}\\
 &\le 2\delta\|D_\alpha\|_{\rm HS}
      +\|D_\alpha G_i-U\circ(\Psi_\alpha y_i)\|_{\rm HS}\\
 &\hspace{8mm}+\|D_\alpha(G_i-J_i)\|_{\rm HS}
                  +2\|D_\alpha(1-R)\|_{\rm HS}.
 \end{split}
\]
第二步先把 \(D_\alpha(J_i^0-q)\) 换为 \(D_\alpha(J_i-q)R\)，付最后一项，再用帽支撑。吸收 \(2\delta\) 后有
\(\sum_\alpha\|D_\alpha\|_{\rm HS}^2\le C\mathcal B_1\)。给每个 \(i\) 独立挑 \(\|D_{il}\|_{\rm HS}\) 最小的门槛 \(q_i\)。**所有选中帽的平方和至多 \(C\mathcal B_1/M\)**，而未乘旧误差的 \(M^2\mathcal K\) 仍只是基础加项。

在零类内接收 \(y_i>q_i\)，旧正编号保持原样。原先不同的邻带仍只支付一次错配。新增错配只发生于原先都属零类的邻带。若有一带落入选中门槛的 \(\delta\) 邻域，按 W9 的逐点权比较共付
\(C(\mathcal K+\mathcal B_1/M)\)。否则某个 \(y_i\) 的差至少 \(2\delta\)，由 L24 第一行付 \(C M^2\mathcal K\)。若新零类核为 \(H_0^{\rm new}\)，还由 L24 第二行得
\[
 \|H_0^{\rm new}\|_{\rm HS}^2
   \le10\left(\|H_0\|_{\rm HS}^2-\sum_i\|G_i^0\|_{\rm HS}^2\right)
   \le C(\mathcal T(R)+\sqrt{r\mathcal B}+\mathcal B).
\]
首步用未接收时每个分量至多 \(9/10\)，次步用 L22 及
\(r-\sum_i\|J_i^0\|_{\rm HS}^2\le C\mathcal T(R)\)。取 \(D_*\) 足够大，用 L23 和
\(2\sqrt{r\mathcal B}\le r/D_*+D_*\mathcal B\)。得到
\[
 \boxed{\quad
 \mathcal B_{\rm new}\le(1+C_1/M)\mathcal B+C_1M^2\mathcal K,\qquad
 r_{\rm new}\le \tfrac12r+C_2(N_0+e^{2sc}\mathcal B).
 \quad}                                                           \tag{L25}
\]
两常数与 \(M,c,V\) 均无关。

### 4.4　回到原核

取 \(M=\lceil1+L\rceil,\ j_*=\lceil2(1+L)\rceil\)。从只有零类的
\(\mathcal B_0=\mathcal K\) 出发，L25 给
\[
 \max_{j\le j_*}\mathcal B_j\le C(1+L)^3\mathcal K,\qquad
 r_{j_*}\le2^{-j_*}m+C[N_0+e^{2sc}(1+L)^3\mathcal K].
\]
若提前停止，用 L22 即可。以下所有 \(X^{o(1)}\) 的费用均可由
\(K(1+L)^K(1+V)^K e^{K V\beta(w)}\) 控制。逐轮相加只多付一次 \(1+L\)，
\(N_0=e^{D_*(1+c)}\mathcal K\) 也在此形状内，\(\log w\le L\) 最终成立。每个正编号在产生以后不再改变，产生时有
\[
 \|H_i\|_{\rm HS}\le\tfrac54(1+e_i),\qquad
 e_i=\|G_i^0-J_i^0\|_{\rm HS},\qquad \sum_{\rm 各轮} \sum_i e_i^2
                              \le C(1+L)^4\mathcal K .
\]
因为 \(5/4<\sqrt2\)，如 W20 前的计数，所有秩至少二的 \(B_i\) 的总秩至多 \(X^{o(1)}\)，零类的总秩同样。因此秩一的编号有 \(m+O(X^{o(1)})\) 个。

现在用原核 \(W_s\) 保留同一划分。各核 \(H_i\) 改动的平方和恰为
\(\|W_s-\widehat W_s\|_{\rm HS}^2=M_x(1)\)。因此 L18 的 \(\mathcal R\) 仍为 \(X^{o(1)}\)，原圆的相邻错配费用仍在此阶。对一般相距的两带，按 [W6](../physical-wide119/README.md) 展开分开内积与相邻内积之差。两个谱端都在 \(P\) 内时，用
\(C H^2(\lambda_a^2+\lambda_b^2)\)。求和时记 \(F=\sum H_i^2\) 用原核，L18 给
\(\|F-P\|_{\rm HS}^2\le X^{o(1)}\)，故
\(\sum_{a\in P} H^2\lambda_a^2 F_{aa}\le X^{o(1)}\)
由 L17 和 Cauchy 得到。其余根按 §4.1 和 \(\mathcal R\) 支付。两带相交时另取与两者不交的第三带。此论证也适用于 \(D\in[A,A+2]\) 的原圆。

令 \(p_i\) 暂为原圆上各类真实概率，按 W11 逐类比较核的平方根，
\[
       \sum_i(\sqrt{Z_x(A)p_i}-\sqrt{\operatorname{rank}B_i})^2
                   \le X^{o(1)} .
\]
因为 \(|\sqrt{W_s W_{A-s}}-W_s|\le|W_s-W_{A-s}|\) 逐点成立，L17 控制其平方和。照 W20 删除异常秩、再删
\(|\sqrt{Z_x(A)p_i}-1|>1/L\) 的编号，合计概率 \(X^{-1+o(1)}\)，余下数目为 \(m+O(X^{o(1)})\)。如需补号，给新编号各 \(1/m\)，将保留编号等比例重定标，过多的编号先交回待分配部分。只需改动 \(X^{-1+o(1)}\) 的真实概率。按原格可测重分配后得到 L15。若要把 \(m\) 改成 \(\lfloor X\rfloor\)，同一论证再付这一量级。

**保持不变性。** 迭代在 \(\widehat W\) 上，因此核、初始分组、中点函数与硬读数对每张端片的平移分别不变。\(R\) 的像在 \(P\) 内，Gauss 投影也保留。实际原片为紧连通非平凡群的有限积，按 [W16](../physical-wide119/README.md) 可用空间基本面实特征标和作分位数，它是非恒实解析的规变和平移不变量。两个端片的和仍对各自平移和端点交换不变，水平集在 Haar 及真实联合律下为零测集。故最后重分配也具有这些不变性。若只用有限原子表，则不能假定可无代价分割原子。

## 5　整带的乘积律

### 5.1　先在宽与间隙都至少为一时估条件互信息

这里均用原核。令 \(D\in[A,A+2]\) 为实际周长。上节最后的重配也只改变 \(X^{o(1)}\) 的 \(W_s^2\) 逐点质量，因为
\(W_s^2\le 2W_s W_{A-s}+2(W_s-W_{A-s})^2\) 逐点成立，右侧最后一项由 L17 控制。因此同一标签在 \(D\) 圆上仍有任意两平移间错配 \(X^{-1+o(1)}\)。用 \(W_{D-s}\) 再比较一次平方根，标签律 \(p^{(D)}\) 满足
\[
 \sum_i\big(\sqrt{p_i^{(D)}}-1/\sqrt m\big)^2\le X^{-1+o(1)},
 \qquad \log m-H(p^{(D)})\le X^{-1+o(1)} .
\]
后一步对 \(0\le z\le m\) 用
\(z\log z-z+1\le K(1+\log m)(\sqrt z-1)^2\)，在 \(z\) 靠近一处作 Taylor，其余分段即得。这里 \(H(\cdot)\) 表示离散熵。

若两条闭带 \(Y,Y'\) 的宽度和两侧空弧各至少为一，则对其中任一条带内的上述标签 \(A_*\) 有
\[
                       I_D(Y:Y'\mid A_*)\le X^{-1+o(1)} .         \tag{L26}
\]
核对 [W22–W24](../physical-wide119/README.md) 中的增长形状费用如下。对 \(1\le l,l'\le D-1\) 记
\[
 Q_l=(W_l\circ W_{D-l})/Z_x(D),\qquad \mathcal L(l)=E_{Q_l}\log W_l.
\]
在实际核 \(W_1\) 处展开两密度，二次余项的一范数由 L17 支付。线性项用 L4，因
\(\|W_l+W_{D-l}-W_{l'}-W_{D-l'}\|_{\rm tr}\le X^{o(1)}\)。
在 \(P\) 内常数和一次项抵消，余项相加至多 \(C H^2\sum_P\lambda_i^2\)。在窗外用 L17 的时间至少一的尾和。故
\({\rm TV}(Q_l,Q_{l'})\le X^{-1+o(1)}\)。

取 \(D_1(x)=e^{Hc}W_1(x,x)\)，
\(R_l=W_l/\sqrt{D_1(x)D_1(y)}\)。按谱序及 Cauchy，\(0<R_l\le1\)，且
\[
 E_{Q_l} R_l^{-1}
     \le \|W_{D-l}\|_{\rm op}\int D_1(x)\,dx/Z_x(D)
     \le X^{o(1)} .
\]
在 \(\mathcal L(l)-\mathcal L(l')\) 中两边缘相消可换成 \(\log R\)。两密度的余质量 \(\delta\) 各付
\(\delta\log(X^{o(1)}/\delta)\)。在共同部分 \(\min(Q_l,Q_{l'})\) 上用
\(\log(W_l/W_{l'})\le W_l/W_{l'}-1\)，改为用 \(Q_{l'}\) 积分的上端多付 \(\delta\)，所得积分为 \(Z_x(D+l-l')/Z_x(D)-1\)。其时间至少二且至多 \(2H\)。交换两者得
\[
             |\mathcal L(l)-\mathcal L(l')|\le X^{-1+o(1)}.
\]
在 \(I_D(Y:Y')\) 中各带内路径权消去，留下 \(\log Z_x(D)\) 加两项空弧的 \(\mathcal L\) 减去两项补弧的 \(\mathcal L\)。因四个时长和各自的补时长都至少为一，
\(I_D(Y:Y')\le\log m+X^{-1+o(1)}\)。在另一条带内读平移标签，按错配和熵界即得 L26。

### 5.2　先看宽与空弧都至少为一的版本

**宽带本身就能读到标签。** 各带取带内起点及后 \(1/2\) 的端片给出 \(A_i\)，\(A_*=A_1\)。每处空弧内距起点 \(1/2\) 留一张完整片 \(Z_i\)，记整组为 \(Z\)。给 \(Z\) 后独立，再给 \(A_1\) 后仍独立。对任一目标带 \(Y_i\)，只把它到相邻两张 \(Z\) 的空段各自补至至少一，已经足够长的保持不动。**没有一条可见带或带内的标签需要改变。** 新几何中 \(Y_i\) 和从 \(Z_i\) 绕行到 \(Z_{i-1}\) 的对面带均宽至少一，两个间隔也均至少一。若 \(i=1\)，\(A_1\) 在目标带内，否则在对面带内。于是 L26 直接适用。在下面的 L28 与条件乘积比较中始终取同一个 \(A_1\)，无需换标，亦不需扩大 \(Y_i\)。这样便有 L27，再按 §5.4 得 L16。整个比较在同一个 \(Y_i,Z,A_1\) 字母空间上进行，只改未报出的两段传递。

### 5.3　半个空弧只按平方根计费，及可见带更短时的改动

现在允许每条可见带宽为零，但空弧仍至少为一。在每处空弧内距左端正好 \(s=1/2\) 取完整片 \(Z_i\)，到下一条可见带也至少为 \(s\)。记 \(Z=(Z_1,\ldots,Z_k)\)。给定 \(Z\)，各可见带落在不同的原桥中，故精确独立。再给定 \(A_*=A_1\) 仍独立，因为它只读 \(Y_1\) 和已经给定的 \(Z_1\)。

记 \(d_{\rm H}^2(P_1,P_2)=\|\sqrt{dP_1}-\sqrt{dP_2}\|_2^2\)，用任意共同支配测度。对每个 \(i\) 要证
\[
       E\,d_{\rm H}^2\left(\mathcal L(Y_i\mid Z,A_*),
                            \mathcal L(Y_i\mid A_*)\right)
                                \le X^{-1+o(1)} .                 \tag{L27}
\]
所需比较可以一次只为这一条带进行。先取 \(j\ne i\)，把 \(A_*\) 换成 \(A_j\)。在 \((A_*,Y_i,Z)\) 的律上，此步平方根距离的平方至多 \(2\Pr(A_*\ne A_j)\le X^{-1+o(1)}\)。接着把 \(Y_i\) 到左右两张相邻 \(Z\) 片的空段各自加长至至少 \(3/2\)，已经足够长的保持不动。保留每条 \(Y_j\) 及全部 \(Z_j\) 的原片和带内边，只在空段增加实际整步。新周长 \(D\le A+2\)。前面特意换一个标签，是为了让第 \(j\) 带右端到 \(Z_j\) 仍为 \(s\)。

一次换段，旧空段核为 \(U_0\)，新核为 \(B_0\)，补弧核为 \(V_0\)。将其余不变的正权全积掉，未归一平方根差的平方恰为
\[
 \begin{split}
 \int(\sqrt{U_0}-\sqrt{B_0})^2 V_0
 &\le\|U_0-B_0\|_{\rm HS}^2+
           \|U_0-B_0\|_{\rm HS}\|V_0-B_0\|_{\rm HS}
 \le X^{o(1)} .                                                   \tag{L28}
 \end{split}
\]
这里用 \((\sqrt u-\sqrt b)^2 b\le(u-b)^2\) 和
\((\sqrt u-\sqrt b)^2\le|u-b|\)。所有三个时长皆至少为 \(1/2\)，只要 L17 的平方上端。归一时由逆三角不等式，单位向量之差至多为原差的两倍除以原范数。两次替换后，保留前面选定的同一个未跨改动段的标签，原律与新律在这些记录上的 \(d_{\rm H}^2\) 至多 \(X^{-1+o(1)}\)。此处不声称新旧律的一范数也满足同样的二次上端。

新几何内把 \(Y_i\) 向两侧各加 \(1/2\) 的内部余量，另取从右邻 \(Z_i\) 绕行到左邻 \(Z_{i-1}\) 的整条补带，包含其余可见带及全部 \(Z\)。即使只剩一张宽为零的可见片，补带仍有两段各至少 \(1/2\) 的余量。两条较宽带及其间隙都至少为一。\(A_j\) 在补带内。故由 L26 和条件数据处理，
\(I_D(Y_i:Z\mid A_j)\le X^{-1+o(1)}\)。

对三元律 \(P=\mathcal L(A_*,Y_i,Z)\) 写
\(\mathfrak M P=P_{A_*}P_{Y_i\mid A_*}P_{Z\mid A_*}\)。有
\[
 d_{\rm H}^2(\mathfrak M P,\mathfrak M Q)
 \le d_{\rm H}^2(P_{A_*,Y_i},Q_{A_*,Y_i})
      +d_{\rm H}^2(P_{A_*,Z},Q_{A_*,Z})\le 2d_{\rm H}^2(P,Q).
\]
这是按标签拆分平方根亲和度后用 \(1-ab\le(1-a)+(1-b)\)。令 \(Q\) 为新几何中 \((A_j,Y_i,Z)\) 的律，则
\(d_{\rm H}^2(Q,\mathfrak M Q)\le D(Q\Vert\mathfrak M Q)=I_D(Y_i:Z\mid A_j)\)。L28 和开始的换标费用合给 \(d_{\rm H}^2(P,Q)\le X^{-1+o(1)}\)。用三角不等式回到 \(P\)，再把 \(d_{\rm H}^2(P,\mathfrak M P)\) 按 \((A_*,Z)\) 拆开，即为 L27。

### 5.4　一次项条件消去

在 [#119 W38](../physical-wide119/README.md) 的乘积展开中取
\(P_i=\mathcal L(Y_i\mid Z,A_*),\ Q_i=\mathcal L(Y_i\mid A_*)\)。
余项一范数至多 \(K\sum_i d_{\rm H}^2(P_i,Q_i)\)。给定 \(A_*\) 取均值，所有一次项精确消去，且原律给 \(Z,A_*\) 后的确是乘积。用 L27 得
\[
 {\rm TV}\left(\mathcal L(A_*,Y),
       \sum_jp_j\delta_j\otimes\bigotimes_i\mathcal L(Y_i\mid A_*=j)\right)
                                \le kX^{-1+o(1)} .
\]
最后每个坐标用 \((A_*,Y_i),(A_i,Y_i)\) 的原耦合，按 L15 再付一次，得到 L16。与 [W39](../physical-wide119/README.md) 相比，此处空弧内只需一张隐藏片，短端平方根比较避免了调用低于单位时间的迹上端。

### 5.5　短圆与长圆的定量读法

L15、L16 的显式误差在 \(V=O(L^d)\) 时满足
\[
 \log(2+X\epsilon)\le C_d[\log(2+L)+V\beta(w)].
\]
即使 \(V\beta(w)\) 接近 \(L/\log(2+L)\)，此处也没有 \(L/\log\log L\) 的附加损失。固定 \(k\) 时可把 L2、L15、L16 误差相加。若 \(k\) 也增大，\(k\le A\le V\)，同一形状上端可以吸收任何固定次的 \(k\) 因子。在同一有限前缀的多组几何上，可先各自用此式。多次操作的 TV 相加前须核对作用在同一份可测资料上。

在 [#119 W1](../physical-wide119/README.md) 原来的固定紧形状上，设两端片的实际间距为圆周的 \(s_0\le1/4\)，\(s_0^{-3}=o(L)\)。此时上述推导还给
\[
              \log(2+X\epsilon)\le C[\log(2+L)+s_0^{-3}] .
\]
具体以 \(2s_0\) 个原圆周为新单位，故本节 \(s=1/2,\ A=1/(2s_0)\)。L17 改用 [#118 C2–C4](../physical-label118/CIRCLE.md) 的原短时上端。新单位下 \(t\in[1,2H]\) 对应原来 \(2s_0t\ge2s_0\) 且有固定上端，故基础费用是 \(e^{C s_0^{-3}}\)。这里的 \(c=O(s_0)\) 可由固定空间首根得到。L7 也只用对应的三个时间。于是 \(Hc=O(1)\)，多项式的 \(H\) 因子均可吸收进同一费用，L25 的迭代不变。若按 W39 取正间距可见带，可将其标签间隔取原最短间隙的四分之一。该推论只在紧形状有原短时上端时使用，长空间仍按 L1–L17 的费用。

## 6　复算与边界

### 6.1　仅按转移和一格亏量，不能再改进 \(X\) 的指数

下面是单方向正核的有限格反查。取 \(m+1\) 个色块，每块有 \(q\) 个角点，\(q\) 为偶数。平移同时转动各块。前 \(m\) 块各取均匀投影 \(\Pi_q\)。末块取圆上的连续时间最近邻对称随机游走 \(B_t\)，Fourier 根为
\[
   e^{-t\omega_j},\qquad
   \omega_j=\frac{q^2}{2\pi^2}(1-\cos(2\pi j/q)),\qquad 0\le j<q .
\]
记全体点的均匀投影为 \(\Pi\)，固定 \(\gamma>0\)。对 \(t>0\) 置
\[
        W_t=\operatorname{diag}(\Pi_q,\ldots,\Pi_q,B_t)
                                      +(e^{\gamma t}-1)\Pi.
\]
这是正时严格逐点正、自伴正半定、满足半群律的核。前 \(m\) 块在任一正时间就投影掉各自的非常数部分，这和允许零热根的有限格设定相容。若要求所有正时间的谱也严格正，可把前 \(m\) 份 \(\Pi_q\) 换成 \(\Pi_q+e^{-q^2 t}(I-\Pi_q)\)，先固定 \(m\) 再送 \(q\to\infty\)，下述极限不变。

每个固定 \(t>0\) 的 \(Z(t)=m+O_t(1)\)。固定 \(m\) 先令 \(q\to\infty\)，一格亏量趋零，因为
\(\omega_j\ge c\min(j,q-j)^2\)，且 \(1-\cos(2\pi j/q)\) 在两端每个固定频率都趋零。非零动量热权与三点误差有界。取周长二，读两张对径片。只在两点均属末块时报告其角差的余弦，别时报零。以
\[
       b_0=1+(e^\gamma-1)/(m+1),\qquad b_j=e^{-\omega_j}\quad(j\ne0)
\]
记末块 \(W_1\) 的 Fourier 系数。报告均值为
\[
        Z(2)^{-1}\sum_j b_j b_{j+1}
                \ \ge\ \frac{2e^{-1}}{Z(2)} ,                    \tag{L29}
\]
循环下标，最后一步用 \(\omega_1\le1\)。将第二片单独平移半圈，报告变号。故两律 TV 至少为 L29 的右端。此处 \(X_{\rm ex}=Z(1)^2/Z(2)=m+O(1)\)，正好有 \(1/X_{\rm ex}\) 级的位移效应。保留二片周围互不相交的整带只会增加可测 TV。此例不实现四维换基、压强表或 Wilson 历史，不能当作普通 S1 与全部上游输入的反例。

### 6.2　脚本

在项目根目录运行

```sh
python3 -I -B math_tools/handoffs/2026-12-15/physical-long120/check.py
```

脚本只用标准库。接缝部分用整数核和有理计数，对 53,600 条带记录核对 52 个完整平移及所有剩余缝，按轨道枚举 L9。外推用 3,500 个标量和 50 组形状检验。18 组投影前后的对称正转移核核对 L17–L25 所用的三角交叉项、四弧恒等式、分组压缩和四次矩界。另构造 12 组含真剩余投影的多道门槛测试，48 个帽有正质量，核对 L24–L25 采用的压缩、正性和四次矩比较。11 组实际端片、空弧中点及隐藏标签律枚举 32,791 条记录，分别覆盖宽度一的带内标签版、较短带的换标版与所有可见带都只有一张片的极端，核对加长两段、条件平方根距离、精确条件乘积及一次项消去。另有 18 组角向扩散检查 L29。有限模型只核查等式和估计方向，不证明四维原表上的费用假设，也没有从横带可独立平移推断物理正隙。
