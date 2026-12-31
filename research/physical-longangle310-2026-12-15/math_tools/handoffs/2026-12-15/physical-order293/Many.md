# 同一厚管内增长数目的平行路

各路不共用纵键，相邻纵路的距离也送到无穷。相对给定同一外部、不同纵路分别用独立管内副本，所有颜色的对称无迹部分仍会按幂次缩小。对同一批路，两两配成标量的输入则保持严格大于一的增益。下文同时给出任意输入可能达到的最大放大率上端。

## 1　清单和读数

取 [Stair P1](Stair.md) 的 \(b,\beta,t,n,m\)。在同一段 \(b\) 步内取第一横坐标为
\[
                  z_i=(i-1)m e_1,\quad 1\le i\le m .
\]
每根纵路 \(X_i\) 在首片从公共起点沿第一横轴走到 \(z_i\)，沿纵轴直走 \(b\) 格，末片沿第一横轴回到公共终点。首末横接头允许共用，一直保留在记录中。给 \(O\) 为除了这段纵步、截面 \(D=[-4n,4n]^3\) 内纵键以外的全部原场。所有前缀使用同一份 \(O\)。有 \(\max|z_i|<m^2\ll n\)，所有读位置都深在同一管内。记 \(A_i=\operatorname{Ad}X_i\)。在 \(\mathcal V_r=(\mathbb R^3)^{\otimes r}\) 上，\(1\le r\le m\)，比较
\[
 C_r=E[\bigotimes_{i\le r} A_i\mid O],
               \qquad D_r=\bigotimes_{i\le r}E[A_i\mid O].
\]
\(C_r\) 保留同一份原场。\(D_r\) 对每条路分别用给 \(O\) 后独立重抽的完整管内场。对 \(v\in\mathcal V_r\) 取
\(f_v(u_1,\ldots,u_r)=\langle v,\bigotimes_i u_i\rangle\)，\(u_i\) 属于单位二球。积均匀颜色律下其方差为 \(3^{-r}\|v\|^2\)。两项正是这些函数的两种平均搬运，最终的方差比记作
\[
       V_r(v)=\frac{\|C_rv\|^2}{\|D_rv\|^2},\qquad
       V_r^{\rm int}(v)=\frac{E\|C_rv\|^2}{E\|D_rv\|^2}.
\]
令 \(\mathscr H_r\) 为对称无迹子空间，即同时在任意两槽对称、任意两槽取迹为零。\(r=1\) 时取全空间。例如
\(\Re[(e_1+\mathrm i e_2)^{\otimes r}]\) 就是非零元素。求和遍历该空间的正交基后再作比，得到两个端点点规不变的迹比，结论不变。

置 \(H_{ij}=G_D(z_i,z_j)>0\)，\(S_r=t\sum_{i<j\le r}H_{ij}\)，\(S_1=0\)。在同一个概率至少为 \(1-O(n^{-1/8}\log(2n))\) 的事件上，每个 \(D_r\) 可逆，且对所有 \(r\le m\) 及 \(0\ne v\in\mathscr H_r\)
\[
 \boxed{\quad
   \log V_r(v)=-8S_r+O(n^{-1/4}),\qquad
   \log V_r^{\rm int}(v)=-8S_r+O(n^{-3/8}\log(2n)).
 \quad}                                                            \tag{M1}
\]
积分式不需事件，且可按记录选择该空间的单位输入。因为
\[
 S_r-S_{r-1}\ge c/m\quad(r\ge2),\qquad
 S_m=\frac{t}{4\pi}(\log m+\gamma_{\rm Euler}-1)+O(m^{-1}+m^2/n),   \tag{M2}
\]
两种比值都在每增加一条路径时严格下降。最终为
\[
            e^{2t(1-\gamma_{\rm Euler})/\pi}m^{-2t/\pi}(1+o(1)).
\]
这里比较的是逐个前缀的相对量，增加路径也增加输入槽数。对同一固定维数的真实颜色读数逐段比较，见 [Stair P3–6](Stair.md)。

**反向检验。** 在同一份表上，令 \(r=2\lfloor m/2\rfloor\) 并取
\[
           v=\bigotimes_{j=1}^{r/2}
                       \left(3^{-1/2}\sum_{a=1}^3 e_a\otimes e_a\right).
\]
此输入在公共点规下不变。对两种方差比均有
\[
 \boxed{\qquad e^{2t/\pi-o(1)}\ \le\ V_r(v)\
      \le\ \sup_{0\ne w\in \mathcal V_r}V_r(w)\
      \le\ e^{4t\log(2)/\pi+o(1)} .\qquad}                          \tag{M3}
\]
积分版本换成 \(V^{\rm int}\)。这给出不能从 M1 直接删除所有中性信息的实场检验。两种方差本身都可能很小，放大指共同管内副本相对于独立副本的方差之比。

## 2　消掉各路自己的因子后留下的有限算子

令 \(J_{i,\alpha}\) 是第 \(i\) 槽单位纯虚四元数方向 \(e_\alpha\) 的伴随李导数。其算子范数为二，反自伴，
\(\sum_\alpha J_{i,\alpha}^2=-8I\)。不同槽对易。置
\[
 B_{ij}=\sum_{\alpha=1}^3 J_{i,\alpha}J_{j,\alpha},\qquad
 \mathcal G_r=\sum_{i<j\le r}H_{ij}B_{ij},\qquad
        d_r=\exp[-4t\sum_{i\le r}G_D(z_i,z_i)] .
\]
\(B_{ij}\) 自伴，在该两槽的标量、反对称、对称无迹部分分别为 \(8,4,-4\)。这由
\(2B_{ij}=\sum_\alpha(J_{i,\alpha}+J_{j,\alpha})^2+16I\) 和两槽的三种 Casimir 给出。共用一槽的不同 \(B_{ij}\) 通常不对易。下面使用**和的指数**。对所有两槽同时取对称无迹时，
\[
       e^{t\mathcal G_r}|_{\mathscr H_r}=e^{-4 S_r}I,
       \qquad e^{-4S_r}I\preceq e^{t\mathcal G_r}\preceq e^{8S_r}I .
                                                                    \tag{M4}
\]

给出维数增长时的误差。与 Stair 同一首末横向树规，全部横接头在树规中为一。用 \(U_a\) 表第 \(a\) 步在前 \(r\) 槽的 [Rows R4](../physical-tube288/Rows.md) 中心旋转张积。取
\(d=d_r^{1/b}\)，按 [Stair P7](Stair.md) 记该步的两个原条件平均为 \(C^{[a]},D^{[a]}\)。对 \(1\le q\le n\)，
\[
 \left\|\,
     \|C^{[a]}/d-e^{\mathcal G_r/\beta}U_a\|_{\rm op}
                +\|D^{[a]}/d-U_a\|_{\rm op}
             \,\right\|_{L^q}
      \le C r^3 n^{7/2} q^{3/2}\beta^{-3/2}.                         \tag{M5}
\]
为复核维数，设各截断对数的颜色坐标为 \(\xi_{i,\alpha}\)，
\(F=\sum_{i,\alpha}\xi_{i,\alpha}J_{i,\alpha}\)。则
\(\|F\|_{\rm op}\le2\sum_i|\xi_i|\)，三次余项在 \(L^q\) 中至多
\(C r^3(nq/\beta)^{3/2}\)，截断例外也由逐槽三次矩支付。记 \(E_o\) 为给 \(O\) 的条件平均。按单步指数二次展开，减去 \(e^{E_oF}\) 后的主项等于
\[
 \frac12\big(E_o F^2-(E_oF)^2\big)
       \simeq Q=\beta^{-1}
           \left[-4\sum_i G_D(z_i,z_i)I+\mathcal G_r\right].
\]
此处误差 \(L^q\) 范至多 \(C r^2 n^{7/2}q^{3/2}\beta^{-3/2}\)，因为 P7 的 R3 协方差估计逐对成立，且每对只有九个坐标。\(Q\preceq0\) 由格林核矩阵正性和反自伴导数给出，\(\|Q\|\le C r^2/\beta\)。把 \(e^{E_o F}+Q\) 换成 \(e^Q e^{E_oF}\) 再付
\(C r^4/\beta^2+C r^3(nq)^{1/2}\beta^{-3/2}\)，可吸收。各独立槽的版本直接逐槽换，费用只线性增长。因 \(1/d\le e^{4gr/\beta}\)，得 M5。不取 \(3^r\) 个矩阵元的并集。

按 P8 对每一前缀取 \(q=n\) 再作并集，除概率 \(m e^{-n}\)，各前缀的 M5 左侧内层误差按 \(b\) 步求和均至多 \(C m^3/n\)。写此事件为 \(G\)。


## 3　逐个前缀的余项与主项

由 [Stair P12](Stair.md) 和 Rows R3 后的内部格林核估计，一致地有
\[
       H_{ij}=\frac{1}{4\pi m(j-i)}
                  +O\big((m(j-i))^{-3}+n^{-1}\big),\qquad i<j .
\]
这里 \(m^2=o(n)\)，故各项均与首项可比，\(S_r-S_{r-1}\asymp t \sum_{h<r}h^{-1}/m\)。
当 \(r=m\) 时，主项按间距 \(h\) 有 \(m-h\) 对，求和给
\((t/4\pi)(\sum_{h=1}^{m-1} h^{-1}-(m-1)/m)\)。累计误差
\(O(m^{-2}+m^2/n)\)。这就给出 M2。

记第 \(a\) 步到最末的中心乘积为 \(W_a^{(r)}=U_a\cdots U_b\)，
\(U^{(r)}=W_1^{(r)}\)。定义
\[
 Z_*=\frac1\beta\sum_{a=1}^b\sum_{i<j\le m} H_{ij}
        \|(W_a^{(m)})^{-1} B_{ij} W_a^{(m)}-B_{ij}\|_{\rm op}.
\]
每项只依赖两个槽。将这两槽的中心都和第一槽比较，换成第一槽后与 \(B_{ij}\) 对易。每列到第一列的距离至多 \(m^2\le n\)，故 [Stair P9](Stair.md) 所用的 Rows R9–10 末段界给两个相对弦距的 \(L^2\) 范均至多 \(C/\sqrt n\)。由三角不等式，
\[
                  \|Z_*\|_2\le C S_m/\sqrt n .                      \tag{M6}
\]
任一前缀都由同一非负和控制。即使槽数增长，单项估计也不带其他槽的因子。

在 \(G\) 上用 Stair P10 的有序乘积估计、M4 的上端和 M6 的定义得
\[
 \begin{split}
  \|D_r/d_r-U^{(r)}\|_{\rm op}&\le C m^3/n,\\
  \|C_r/d_r-U^{(r)}e^{t\mathcal G_r}\|_{\rm op}
                    &\le C e^{8S_r}(m^3/n+Z_*) .
 \end{split}                                                       \tag{M7}
\]
由 M4，任意单位输入 \(v\) 的理想输出范至少 \(e^{-4S_r}\)。把 M7 的第二项除以该下端后，所有前缀的相对误差可同时由
\[
             F=C e^{12S_m}(m^3/n+Z_*),\qquad
           \|F\|_2\le C n^{-3/8}\log(2n)
\]
控制。这里 \(e^{12S_m}\le C m^{3/\pi}\le C m\)。除 \(O(n^{-1/8}\log(2n))\) 的概率，同时有 \(G\) 和 \(F\le n^{-1/4}\)。因此对所有单位 \(v\)，
\[
               V_r(v)=\|e^{t\mathcal G_r}v\|^2(1+O(n^{-1/4})).
                                                                    \tag{M8}
\]
对预定的单位 \(v\) 有积分版本，相对误差为 \(O(n^{-3/8}\log(2n))\)。事实上在 \(G\) 上，归一化后的平方误差由 \(2F+F^2\) 控制。在 \(G^c\) 上，实际算子范至多一，归一化平方放大至多 \(d_r^{-2} e^{8S_r}\le e^{Cm}\)，乘 \(m e^{-n}\) 即可。只要 \(\|e^{t\mathcal G_r}v\|\) 是常数，同一证明也允许按记录选择单位输入。应用 M4 得 M1。由 \(n^{-1/4}=o(1/m)\)，每次加入新路都得到严格差值。

## 4　配成标量的反例与统一上端

对 M3 的配对向量，若 \(i,j\) 是一对，\(\langle v,B_{ij}v\rangle=8\)。否则在某一对中只有一个槽带反自伴导数，该槽的平均为 \({\rm Tr}(J_\alpha)/3=0\)。故
\[
 \langle v,\mathcal G_r v\rangle=8\sum_{j=1}^{r/2}H_{2j-1,2j}
                   =\frac1\pi+o(1).
\]
对 \(v\) 的谱测度用 Jensen 得
\(\|e^{t\mathcal G_r}v\|^2\ge e^{2t/\pi-o(1)}\)。

为求上端令 \(K\) 为去对角的 \(H\)，即 \(K_{ii}=0,\ K_{ij}=H_{ij}\ (i\ne j)\)。由第 3 节的估计及绝对行和，\(K\) 与去对角矩阵 \(1/(4\pi m |i-j|)\) 的算子范差至多 \(C(m^{-3}+r/n)\)。用 \(0<s<1\) 的正核
\(T_s=(s^{|i-j|})\)。其 Fourier 乘子
\((1-s^2)/(1-2s\cos\theta+s^2)\) 下端为 \((1-s)/(1+s)\)，零延拓到整数轴即可用于任意有限截断。故
\(\int_0^1 (T_s-I)ds/s\succeq -2\log(2) I\)，逐项积分恰得去对角矩阵 \(1/|i-j|\)。于是
\[
 K\succeq-\delta_m I,\qquad
 \delta_m=\frac{\log 2}{2\pi m}+C(m^{-3}+m/n).
\]
应用到向量列 \((J_{i,\alpha}w)_i\)，
\[
       \mathcal G_r=-\tfrac12\sum_{ij,\alpha} K_{ij}
                J_{i,\alpha}^*J_{j,\alpha}
             \preceq4r\delta_m I\preceq(2\log(2)/\pi+o(1))I .
\]
M8 给出 M3。积分上端逐个预定单位向量使用相同常数即可。对按记录选的单位向量，也可在 M7 中用此统一上端控制平方再积分。

## 5　增长槽数的熵

记 \(h_r(v)={\rm Ent}_{\nu^r}(1+f_v)\)，取 \(v_r\in\mathscr H_r\) 且 \(0<\|v_r\|\le\delta\le1/4\)。令
\[
       E_r(v_r)=\frac{h_r(C_r v_r)}{h_r(D_r v_r)},\qquad
       E_r^{\rm int}(v_r)=\frac{E h_r(C_r v_r)}{E h_r(D_r v_r)} .
\]
每个 \(r\) 允许不同的预定输入。由某一槽反射，奇次平均为零。偶次平均至多 \(3^{-r}\|v\|^{2k}\)。因此对 \(0\le s\le 1\)，
\[
 h_r(v)=\frac{3^{-r}}2\|v\|^2(1+O(\|v\|^2)),\qquad
 \left|\log\frac{h_r(sv)}{s^2h_r(v)}\right|
                   \le C\|v\|^2(1-s^2).
\]
第二式在零点取极限，来自逐项用 \(1-s^{2k-2}\le(k-1)(1-s^2)\)。又
\[
     d^2 h_r(v)[w,w]=\int \frac{f_w^2}{1+f_v}d\nu^r
                    \le 2\cdot3^{-r}\|w\|^2 .
\]
保留 \(3^{-r}\) 后，每一步的相对误差均与槽数无关。理想共同输出是 \(d_r e^{-4S_r}U^{(r)}v_r\)。不同槽的独立旋转保持 \(h_r\)。对 M7 复用 Stair P13 的球内 Hessian 估计，得
\[
 \log E_r(v_r)=-8 S_r+
                   O(\delta^2 d_r^2\min(1,S_r)+n^{-1/4}).             \tag{M9}
\]
积分版将末项换成 \(n^{-3/8}\log(2n)\)。由 \(d_r^2\le e^{-2r/3}\)，且对 \(r\ge2\) 有 \(S_r\le C r(S_r-S_{r-1})\)，可先取充分小的固定 \(\delta\)，再取充分大 \(n\)，使相邻两步的总误差小于 \(4(S_r-S_{r-1})\)。首步 \(E_1=1\)。故两种熵比都逐个前缀下降，末步都有 M1 的相同渐近。

