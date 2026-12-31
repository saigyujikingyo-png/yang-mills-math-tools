# 只读原空间片的典型壳检验

2026-12-17。DK67–79。用 [DK38–50](TYPICAL.md) 的同一原律、更新及 [DK53](TRANSLATE.md) 的好壳，例外壳概率至多 \(Ce^{-cV^{1/8}}\)。取原片位 \(t_*=-L/8\)。本页的单份读数 \(h\) 只读该片的空间边，逐场为单位两实列，点规不变及中心偶。所以
\(\|(1-\Pi_{\mathcal S})h\|=0\)，与 [DK60](ADDITIVE.md) 不同。取 \(z=(I-P)Jh\)，仍对任意预定整色有
\[
 \boxed{\begin{aligned}
 &\|z\|_{\infty,E}\le4,\qquad \|z\|_E^2\ge c,\qquad
   \|P Jh\|_E^2\le Ce^{-cV},\\
 &\langle z,(1-T)z\rangle_E+\langle h,H_0h\rangle_\rho
    \le \begin{cases}
        C\beta^{-1/6}&\text{固定位置，可同时取至少 }cL^3/\beta^{1/2}\text{ 个独立方向},\\
        C\beta^{-1/10}&\text{全空间平移不变的一对实列}.
        \end{cases}
 \end{aligned}}\tag{DK67}
\]
两个构造都在预定的同一片位。**没有取得时间平移不变**。这里的两实列也没有强制为硬标签，时间尺度仍短于 EX97 所用时长。

## 1　读数与它的四维变分

在 DK43 的盒内把时间原点挪到 \(t_*\)，沿 \(1,2,3,0\) 建树，到时间坐标时允许正向或反向。空间根仍在空间角上。沿用仅有轴 1 分量的实一形式 \(w\)，其纵横各坐标支撑离盒壁有固定比例的余量，取平滑格化的 \(r^{-1}\eta\)，中央时间层的横向变化非零。改取归一
\[
    r\sum_{p\text{ 在片上}}(d_{\rm sp}w)_p^2=1,\qquad
    b_p=r(d_{\rm sp}w)_p,\qquad
    G=\sqrt\beta\sum_{p\text{ 在片上}} b_p O_{x(p)}\operatorname{Im}P_p .
    \tag{DK68}
\]
面方向与无色格外微分一致，\(O_{x(p)}\) 来自到面起点的树路。不在该片的 \(b\) 为零。片上树路不用时间边。\(G\) 在空间根处按伴随变换，标量 \(|G|\) 规不变。\(V_a,F_a\) 仍如 DK44，变分实际支撑遍及四维盒。现在 \(\|d_{\rm lat}w\|_2^2\asymp1\)，DK45 的单位阵主项乘这一数值。故 \(r\le\beta^{1/6}\) 时 DK46 仍给 \(\|F\|_{8,E}\le C\)。

记 \(j=d_{\rm sp}^* b,\ c_i=\sum_{p\ni i}|b_p|\)。平滑格化给
\[
 \|b\|_\infty\le C/r,\quad\|b\|_1\le Cr^2,\quad
 \sum_i c_i^2\le Cr,\quad \|j\|_2^2\le C/r .
\]
只对面求导，按 DK45 把树规固定，在单位场的直接块是有向关联矩阵。令 \(N_{ab}=V_a G_b\)，则
\[
 \|D_i^{\rm dir}G-j_i O_{x(i)}\|_{4,E}\le C r c_i/\sqrt\beta,\quad
 \|N-I_3\|_{4,E}\le C r^2/\sqrt\beta .
 \tag{DK69}
\]
第二式用 \(\sum_i |w_i|c_i\le Cr\)，树路避开所有活动边，\(\langle w,j\rangle=1\)。直接估计和 DK45 一样沿单根更新弧有效。若更新树边 \(i\)，还须补上后代面根的旋转。该项二范至多 \(C\beta^{-1/2}\sum_{p:i\in{\rm path}(x(p))}|b_p|\)，因为弧长和面距各有四范 \(C/\sqrt\beta\)。逐边求和用每条路长度至多 \(4r\)，得
\[
 \sum_i\big(\|\Delta_i G\|_{2,E}^2+\|D_i G\|_{2,E}^2\big)
       \le C(r^{-1}+r^3/\beta+r^5/\beta)\le C/r .
 \tag{DK70}
\]
这里按根求和，导数计三个方向，\(\Delta_i\) 可为单根角向或跨份同名对。坏壳上的导数有多项式粗界，故导数平方的原律上端也成立。

## 2　固定位置的反查

设 \(\psi(G)=\sqrt{1+|G|^2}\)，\(n=\nabla\psi\)，\(h=(\cos\psi,\sin\psi)\)。先取 \(r=\lfloor\beta^{1/6}\rfloor\)。沿用 DK46，但把第二份储备换成该盒内一根时间边 \(\tau\)，即
\[
 R'=\sum_{i\in\tau}g_i'D'_i,\quad Q'=|g'_\tau|^2,\quad
 H'=3\sum_{p\ni\tau}\operatorname{Re}P'_p,\qquad
 Z_a=Q' V_a-F_a R',\quad Z_a^*1=H'F_a .
 \tag{DK71}
\]
有 \(\|Q'\|_{4,E}\le C\) 及 \(|H'|\le18\)。对只读第一份场的任意 \(\Phi\)，有 \(E_E Q'\Phi=E_E\bar Q'\Phi\)，这里 \(\bar Q'\) 是 DK41 的稠密时间边组平均。这一步只用第二份的独立平移对称，不用壳内独立性。故 \(\|\bar Q'-18\|_{2,E}=o(1)\)，\(\bar Q'\) 逐场有界。对 \(H'\) 也有对应结论。

令 \(u=E_E |n(G)|^2\)。在 DK71 按总能壳分部，得
\[
 C\sqrt{u}\ \ge\ E_E H' F\cdot n
  = E_E Q'\sum_{a,b}N_{ab}\partial_b n_a
  = 18 E_E\operatorname{tr}\nabla n-o(1)\ \ge\ 36(1-u)-o(1).
\]
末步因 \(\operatorname{tr}\nabla n=(3-|n|^2)/\sqrt{1+|G|^2}\ge 2(1-|n|^2)\)。所以 \(u\ge c\)，无需任何 \(G\) 的矩上端。取两列对偶读数
\[
 B_\ell=\left(\sum_a \partial_a h_\ell(G) Z_a\right)^*1
     = H'\sum_a F_a\partial_a h_\ell
         -Q'\sum_{a,b}N_{ab}\partial_{ab} h_\ell .
 \tag{DK72}
\]
其二范有界。由 DK50 同一跨份推进，\(PB_\ell=0\)。因为第二份只动时间边，\(R'h(U')=0\) 精确成立。因此
\[
             \langle B,Jh\rangle_E=E_E Q' n^\top N n
                    =18u+o(1)\ge c .
\]
这给 DK67 的下端，上端用 DK70 及 SC17，固定投影的指数上端按 DK59 的 SC4 论证。取同片上连外扩都互相分开的 \(N_0\ge c(L/r)^3\) 个盒。每只盒的 \(B\) 与别盒的 \(B,Jh\) 都正交，由 DK72 的切向分部。和 DK38 同理，用 Bessel 得线性组合的共同下端，粗能窗上端由逐边互不重叠。若要标量维数，可在每个盒选配对至少为两列总下端一半的一列，再用 DK39。SC4 的坏壳概率也可对这些列取并集。

## 3　空间平移平均需要的单盒矩

以下取 \(r=\lfloor\beta^{1/10}\rfloor\)。令 \(\Delta_i^{\rm lat}\) 是第 \(i\) 坐标的正格 Laplace，\(\Delta=\sum_i\Delta_i^{\rm lat}\)。为得到统一的矩界，从 DK68 的未归一平滑剖面 \(w_0\) 取 \(w=(r^2\Delta_2^{\rm lat})^4 w_0\) 再归一。固定光滑剖面的第八阶横导数在中央层有非零横向变化即可。归一因子有固定正上下端，所有 DK68–70 的阶数不变。把归一因子并入 \(w_0\)。写 \(d=d_{\rm lat}\)，视 \(b\) 为四维二形式，则
\[
 j=d^* b=(r^2\Delta_2^{\rm lat})^4 j_0,\qquad d^*j=0,\qquad
           \boxed{\ \|G\|_{2,E}\le C.\ }\tag{DK73}
\]
这里 \(j_0\) 是用 \(w_0\) 所得的相同片上电流。下面证明方框，避免对空间平均强加无关的方差下端。

**确定的无色平滑。** 取 \(P_0=I-\Delta/16,\ T_0=r^3\)，
\[
 W=\tfrac1{16}\sum_{n=0}^{T_0-1}P_0^n j,\qquad
 d^*d W=j-P_0^{T_0}j .
\]
最后一式因格外微分与热核对易，\(d^*d+dd^*=\Delta\)。所有支撑在半径 \(O(r^3)\) 内，可作局部提升。以原空间根为原点，\(a(x)=r+|x|_1\)。有
\[
 \sum_x a(x)^l|W(x)|\le Cr^{3+l}\quad(0\le l\le2),\qquad
 \|W\|_\infty+\|d W\|_2\le C,\qquad
 \sum_x a(x)|P_0^{T_0}j(x)|\le C r^{-3/2}.
 \tag{DK74}
\]
确实，\(\|j\|_1+\|j_0\|_1\le Cr\)，两者上确界均为 \(O(r^{-2})\)。\(P_0^n\) 是四轴随机选一后做懒步的 \(n\) 次卷积，每个所选轴的三点权为 \((1,2,1)/4\)。核的一阶前差有带权 \(l^1\) 界
\[
   \sum_x(1+|x|_1/\sqrt{1+n})^2 |\nabla_i^{\rm lat} P_0^n(0,x)|
       \le C/\sqrt{1+n}.
\]
给定各轴的步数，轴 \(i\) 上是 \(4^{-k}\binom{2k}{k+x_i}\)。绝对差零阶和由单峰性为两倍峰高 \(O((1+k)^{-1/2})\)，二阶加权和用单峰两侧分部至多 \(C\sqrt{1+k}\)。其余三轴二矩至多 \(Cn\)。步数 \(k<n/8\) 的概率指数小，遂得该界。把八阶差分配到长度相近的八段核，按带权卷积得
\[
 \sum_x a(x)^l |P_0^n j(x)|
   \le C r(r+\sqrt n)^l \min\{1,r^8/(1+n)^4\}.
\]
上确界相应为 \(Cr^{-2}\min\{1,r^8/(1+n)^4\}\)。求和得 DK74 除 \(\|dW\|_2\) 外的各项。最后，\(\|dW\|_2^2\le \frac1{16}\sum_{n<T_0}\langle j,P_0^n j\rangle\)，因 \(0\le P_0\le1\)。片上 \(j\) 的时间 Fourier 振幅不随时间频率改变。对符号 \(0\le1-\omega/16\le e^{-\omega/16}\) 先积时间频率得 \(C(1+n)^{-1/2}\)，再用第 2 轴八阶差或原 \(j\) 的平方和，得
\[
 \langle j,P_0^n j\rangle
     \le (C/r)(1+n)^{-1/2}\min\{1,r^{16}/(1+n)^8\}.
\]
这里可在无限格积分，因有限步支撑不绕圈。其和有界。

**回到 Wilson。** 在上述扩大盒内沿同样轴序建有正负步的树，保留原片上所有树路。用树规写 \(U_i^{\rm tr}\) 为第 \(i\) 根变换后的边，\(A_i=\sqrt\beta\operatorname{Im}U_i^{\rm tr}\)。由 DK45 的换序面数，\(\|1-U_i^{\rm tr}\|_{4,E}\le C a(x(i))/\sqrt\beta\)。在单位元把面和六钉力作一次展开，余项由局部弦距平方控制，故
\[
 \|G-\langle j,A\rangle\|_{2,E}\le Cr^4/\sqrt\beta,\qquad
 \|O_{x(i)}g_i-(d^*d A)_i\|_{2,E}\le C a(x(i))^2/\sqrt\beta .
\]
内积按边求和，保留色向量。令 \(\widetilde F=\sum_i W_i O_{x(i)}g_i\)，于是
\[
      \|G-\widetilde F\|_{2,E}\le C(r^5/\sqrt\beta+r^{-3/2})\le C .
 \tag{DK75}
\]
首项用 DK74 的二阶加权和，尾项用 \(\|A_i\|_{2,E}\le C a(x(i))\)。这个比较只为获得有界二矩。

还需证明 \(\|\widetilde F\|_{2,E}\le C\)。相应的 \(\widetilde V_a\) 把 DK44 的 \(w\) 换成 \(W\)，允许所有方向。树路若读到本根边，则必在最后一步逆向经过本根。此时 \(O_{x(i)}^\top n_a\) 随 \(U_i\) 的左乘作同向伴随旋转，每个色方向求导后与本方向内积为零。因此 \(\widetilde V_a^*1=\widetilde F_a\)。在 \(\widetilde V_a\widetilde F_a\) 中，直接块逐根按 DK45 与平坦块比较，误差一范至多
\(C\|W\|_\infty\sum a(x)|W(x)|/\sqrt\beta\)，平坦主项为 \(\|dW\|_2^2\)。树导数每条路至多 \(Ca(x)\) 步，每步转速至多 \(C\|W\|_\infty/\sqrt\beta\)，\(\|g_i\|_{1,E}\le C\)，所以也是这一误差阶。由 DK74，两者合计有界。在 DK46 用另一份稠密储备并取 \(\Psi=\widetilde F_a\)，\(H'\ge17,\ Q'\le C\) 即给所需二矩。至此证完 DK73。

## 4　空间平移不变而仍只读一片

用 \(x,y\) 标记片内所有 \(N_1=L^3\) 个平移，记 \(G_x,F_x,V_{x,a},Z_{x,a}\) 等为上述平移，储备时间边也随盒移动。定义
\[
 H_s=(N_1 r^3)^{-1/2}\sum_x\psi(G_x),\qquad
 h=(\cos H_s,\sin H_s),\quad
 Y_x=\sum_a F_{x,a} Z_{x,a},\quad Y=(N_1 r^3)^{-1/2}\sum_x Y_x .
 \tag{DK76}
\]
在本节 \(Y\) 是切向场。\(Y_x^*1=H_x's_x-Q_x'\operatorname{tr}M_x\) 有界二范，互不相交的盒由分部精确正交。每盒只与 \(Cr^3\) 个盒相交，故 \(\|Y^*1\|_{2,E}\le C\)。

置 \(\alpha_{xy}=r\langle d_{\rm sp}w_x,d_{\rm sp}w_y\rangle_{\rm 片}\)。相交盒满足
\[
 \begin{split}
 &\|V_x G_y-\alpha_{xy} O_{xy}\|_{4,E}
       +\sum_a\|V_{x,a}^2 G_y\|_{2,E}\le C r^2/\sqrt\beta ,\\
 &E_E Y_x\psi(G_y)
    =18\,\alpha_{xy}^2 E_E\operatorname{tr}\nabla^2\psi(G_y)+o(1).
 \end{split}\tag{DK77}
\]
第一式的 \(O_{xy}\) 是连接两根的伴随正交阵，按导数下标约定可取转置。直接项按 DK69，剩余树路差按 DK55 的至多 \(Cr^2\) 张面估计，再用 \(\sum_i|w_{x,i}j_{y,i}|\le C\)。若导数落在 \(y\) 的树路，一条路的转速至多 \(C/\sqrt\beta\)，乘 \(\sum|b_p|\le Cr^2\) 及 \(\|\sqrt\beta\operatorname{Im}P_p\|_{4,E}\le C\)。二阶导数可直接算路径乘积，每条连面路径的二阶导数逐场至多 \(C/\beta\)，因为自身树架不受 \(V_x\) 影响，路长 \(Cr\)，单步转速 \(C/(r\sqrt\beta)\)。乘 \(\sqrt\beta\sum|b_p|\) 即证。

第二式先用 DK71 的平移平均把 \(Q_x'\) 换为十八。用 DK46 的稠密储备在 \(\Psi=V_{x,a}\psi(G_y)\) 上分部，得
\[
 E_E F_{x,a}V_{x,a}\psi(G_y)
        = E_E V_{x,a}^2\psi(G_y)+o(1).
\]
余项由 DK42、第一式和 \(\psi\) 的有界一二阶导数一致控制。展开二阶导数，对 \(a\) 求和，正交阵消去即证。DK73 及 \(\operatorname{tr}\nabla^2\psi(G_y)\ge 2/\sqrt{1+|G_y|^2}\) 给正下端。每盒至少有 \(cr^3\) 个 \(\alpha_{xy}\ge1/2\) 的伙伴，分离盒的 \(Y_x\psi(G_y)\) 精确为零。DK77 还给每项二范上端，故
\[
 E_E YH_s\ge c,\quad \|YH_s\|_{2,E}\le C,\qquad
 B=(h'(H_s)Y)^*1=h'(H_s)Y^*1-h''(H_s)YH_s .
 \tag{DK78}
\]
撇号只对正弦余弦的实参数求导。\(B\) 二范有界，\(PB=0\)，\(Y\) 不动第二份片值，故 \(\langle B,Jh\rangle_E=E_E YH_s\ge c\)。无须把 \(H_s\) 减去壳均值，亦无须假设远盒协方差衰减。每根更新只动至多 \(Cr^3\) 个片内平移，DK70 及 Cauchy 给 DK67 第二种上端。结论使用的全空间平均、单位振幅和单片可见性在同一个读数上同时成立。

**反向核对时间平移。** 两种 \(B\) 都是一个切向场的伴随作用于一。该场不动另一对片 \(\mathcal S'=(3L/8,5L/8)\) 中任何一份的空间边，故与那两片的任意双份读数正交。尤其可取 \(J\Pi_{\mathcal S'}h\)，也可取原 \(Jh\) 作半周期时间平移。由同壳配对下端及二范上端，再对总能壳积分，得
\[
       \|(1-\Pi_{\mathcal S'})h\|^2\ge c,\qquad
       \|(1-\Pi_{\mathscr G})h\|^2\ge c .
       \tag{DK79}
\]
后者用 \(\|(1-\tau_{L/2})h\|\le 2\|(1-\Pi_{\mathscr G})h\|\)。这是这两组试量缺少原真号时间平移性的定量证据。
