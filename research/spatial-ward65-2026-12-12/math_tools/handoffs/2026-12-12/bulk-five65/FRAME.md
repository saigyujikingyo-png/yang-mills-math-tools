# 空间片上的小规及其可观测振幅

本页及 [THERMAL](THERMAL.md) 给短带压缩的原场下界。取
\[
      C_0\ell\le L\le\sqrt\beta\,\ell^{-5},\qquad
          a=C_*\ell^3/\sqrt\beta,\qquad b=C_1 a\ell .
\]
\(L\) 是四维辅助盒的边长，\(C_0\) 可先按所需的有限阶数常数取大。用 [HIGH §2](HIGH.md) 及 [GREEN](../bulk-four64/GREEN.md) 在这一盒的**真实外墙**上取合格墙与完整切片律 \(\mu\)。这里不用报告，不需壁格量化。\(L\) 小于 (512) 的范围上端。原小规、合格墙和 \(\|A\|_\infty<a/1000\) 的例外仍为 \(Ce^{-c\ell^2}\)，可直接将较大盒的初始小规限制到所需盒，重新作固定墙对齐。内点方程、协方差与分部积分只需 (514) 及其前提，均在同一大小 \(L\) 的盒中使用。下文始终取 (551) 的固定小常数上端。对固定物理空间的平稳真空也成立，由 (530) 的长圆一致性及局部条件积分可知。

在距四维盒中心固定小比例 \(L\) 以内的一张时间片上，取三维内盒 \(D_s\)，边长 \(c_s L\) 取整，\(c_s>0\) 充分小且固定。只用两端都在 \(D_s\) 的空间边。令 \(A_s\) 为四维切片在这些边上的限制，\(u_s=E_\mu A_s\)。内盒放在 (515) 对尺度 \(L\) 可用的位置。三维差分和散度取自由边界。对实标量边权 \(w\) 假设
\[
         \|w\|_2=1,\qquad d_s^* w=0.
\]
内积符号 \(w\cdot A_s=\sum_e w_e(A_s)_e\) 仍是一个 Lie 向量。我们需要只由该张**原空间片**算出的 \(|w\cdot F|\)，并与同一外墙下的 \(|w\cdot A_s|\) 在自然涨落尺度比较。

## 1　内在的三维框架

对小输入 \(A_s\) 取零均值顶点对数 \(\varphi\) 解
\[
  F_e=\log(e^{\varphi_x}e^{(A_s)_e}e^{-\varphi_y}),
          \qquad d_s^* F=0,\qquad e=(x,y).
\]
有 \(\|F\|_\infty\le b,\ \|\varphi\|_\infty\le C L a\ell,\ 
\|d_s\varphi\|_\infty\le Ca\ell\)。任一满足 \(\|F\|_\infty<2b\) 的 Coulomb 代表只差整体共轭。故 \(|w\cdot F|\) 只读实际原边，无需四维切片的框架。实际原边若无这样的三维小代表，将该标量定义为零。

这里给出所需的核与可微性细节。三维自由盒令 \(G_s=(d_s^*d_s)^\dagger d_s^*\)，对顶点用零均值逆。按 [PROJECTION §1](../bulk-box60/PROJECTION.md) 同样奇偶延拓，周期边长为盒顶点数的两倍，顶点偶延拓，边沿本方向奇延拓。维数换为三，频率环 \(|\theta|\asymp r\) 对一次、二次差分逆核分别给
\(C_N r^{1+j}(1+r|x|)^{-N}\)，\(j=1,2\)。故
\[
        |(G_s)_{xe}|\le C U_2(x-e),\quad
        |(d_sG_s)_{e'e}|\le C U_3(e'-e),\qquad
                U_i(x)=(1+|x|)^{-i}.                             \tag{550}
\]
特别 \(G_s\) 在 \(\|\varphi\|_*=\max(L^{-1}\|\varphi\|_\infty,\|d_s\varphi\|_\infty)\) 中从一致范数算子界为 \(C\ell\)，二到二范数至多 \(CL\)。

写 \(F=A_s-d_s\varphi+\mathcal R(A_s,\varphi)\)。每行余项在 \((A_e,\varphi_x,\varphi_y-\varphi_x)\) 中光滑，线性项为零，第一、三变量同为零时恒为零。故
\[
 \|\mathcal R(A,\varphi)-\mathcal R(A,\tilde\varphi)\|_\infty
    \le C L(a+\|\varphi\|_*+\|\tilde\varphi\|_*)\|\varphi-\tilde\varphi\|_* .
\]
沿第二变量常值方向可用同一右端中 \(L^{-1}\|\varphi-\tilde\varphi\|_\infty\) 的部分。若直接采用此粗上端，系数 \(L a\ell^2\) 在本页端点为常数量级。为有严格压缩，可对本页及下文的 \(L\) 再要求
\[
                       L\le c_*\sqrt\beta\,\ell^{-5}               \tag{551}
\]
其中 \(c_*>0\) 在固定 \(C_*,C_1\) 后取得足够小。用
\(\varphi=G_s(A_s+\mathcal R(A_s,\varphi))\)
在半径 \(Ca\ell\) 球内收缩即得上述代表。若另有小代表，沿边相对旋转增量 \(O(b)\)，锚定一点可取范数 \(O(Lb)\) 的小对数。对两代表关系写同一方程，左边减去常数均值，右边的常值对数输入不贡献，因为常量共轭保持散度为零。由 \(C Lb\ell<1\) 得差为常量。同 [GAUGE (163)–(167)](../bulk-box60/GAUGE.md) 的局部反函数证明，小代表存在集为开集，锚定后光滑。上述标量的零延拓可测。

## 2　真实涨落的导数

给定 \(X\in\mathcal H\) 为四维切片方向，\(X_s\) 为其限制。令 \(W_x=e^{\varphi_x}\)，\(\xi_x=(\dot W_x)W_x^{-1}\)。逐边微分有
\[
    \dot F_e=J_e X_e-(d_s\xi)_e+(\mathcal B\xi)_e,\quad
     \|J_e-I\|\le C L a\ell,\qquad
      |(\mathcal B\xi)_e|\le C b(|\xi_x|+|\xi_y|).
\]
因为对 \(W_x e^{A_e}W_y^{-1}\) 的左平凡化微分，输入项经过 \(W_x\) 的伴随和两份指数或对数微分，顶点项在 \(F_e=0\) 时恰为 \(\xi_x-\xi_y\)。常量 \(\xi\) 只给 \([\xi,F_e]\)，散度为零。因此对 \(\xi^0=\xi-\operatorname{mean}\xi\) 有
\[
          \xi^0=G_s(J X_s+\mathcal B\xi^0).
\]
由 (550) 二到二范数和 \(Lb=o(1)\) 得 \(\|\xi^0\|_2\le CL\|X_s\|_2\)。常量部分由
\(\sum_x D\log_{W_x}(\xi_x W_x)=0\)
确定。各线性系数相差恒等至多 \(O(Lb)\)，故 \(\|\xi\|_2\le C\|\xi^0\|_2\)，一致范数亦然。因 \(d_s^*w=0\)，并且由时间方向的墙上零值沿线求和有
\(\|X_s\|_2\le C\sqrt L\|X\|_d\)，遂得
\[
  |D_X\{w\cdot(F-A_s)\}|\le C L a\ell\sqrt L\|X\|_d,\qquad
  E_\mu|w\cdot(F-A_s)-E_\mu w\cdot(F-A_s)|^2
                       \le C (La\ell)^2 L/\beta.                  \tag{552}
\]
第二式用 (392) 对各颜色取和。没有把不同片的空间 Coulomb 规独立旋转后作向量差。

为估计均值，还需 \(\varphi\) 的逐点变化。对 \(G_s J X_s\) 的一个顶点值作为 \(X\) 的泛函，用 [COVARIANCE (393)](../bulk-three63/COVARIANCE.md) 的四维绿色核在三维片上的限制，以及 (550)，其对偶 \(d\) 范数平方至多
\[
     C\sum_{e,f\subset D_s} U_2(x-e)U_2(e-f)U_2(f-x)\le C'\ell .
\]
三维 \(U_2*U_2\le C U_1\)，由离两端半距和外部倍距环直接求和。由 \(G_s\mathcal B\) 的一致范数上端 \(CL b=o(1)\) 得 \(\|\xi\|_\infty\le C\sqrt\ell\,\|X\|_d\)，故 \(\|D_X\varphi\|_\infty\) 也满足此界。再用 (392) 得
\[
     \max_x E|\varphi_x-E\varphi_x|^2\le C\ell/\beta,\qquad
            \|E_\mu F(A_s)-F(u_s)\|_\infty\le C\ell^2/\beta.        \tag{553}
\]
对第二式，置 \(m=E_\mu\varphi\)。余项每行只读两端及一边，二阶导数有一致上端，Taylor 给
\(E_\mu\mathcal R(A_s,\varphi)=\mathcal R(u_s,m)+O(\ell/\beta)\)，其中用了 (393)、(392) 对单边方差的 \(C/\beta\)。取期望后的零均值方程与 \(u_s\) 方程按同一严格收缩比较，
\(\|m-\varphi(u_s)\|_*\le C\ell^2/\beta\)。代回 \(F\) 即证。相同收缩还给任意两个小输入
\[
                 \|F(A)-F(A')\|_\infty\le C\ell\|A-A'\|_\infty .
\]
所有小球可先扩大固定倍数并调小 \(c_*\)，从而容纳下节的确定平滑输入。

## 3　平滑背景通过内在框架

取 [HIGH (515)](HIGH.md) 的内点平滑逼近 \(v\)，用 (484) 的零阶无 \(\ell\) 损失版本。在整个 \(D_s\) 上且预留固定步数，有
\[
        \|u_s-v_s\|_\infty\le CL^2(a^4+a\ell/(\beta L))
                                      \le C'\ell^2/\beta,\qquad
        \|\nabla^j v_s\|_\infty\le Ca(Cj/L)^j
\]
对 \(1\le j\le k+1,\ k=\lceil C_2\ell\rceil\)。令 \(F=F(v_s)\) 及相应 \(W\)。在较小同心盒上有
\[
              \|\nabla^j F\|_\infty
                    \le C b(C j/L)^j,\qquad 1\le j\le k .          \tag{554}
\]
这里须处理重新定规的边界，不能直接给未知框架套用 \(v_s\) 的前差上端。

记 \(\mathscr C(A)\) 为每个正面有序积的对数。它在原点解析且
\(\mathscr C(A)=d A+\mathcal R_2(A)\)，余项至少二次。内点有
\[
 \begin{split}
       \Delta F&=d^*\{\operatorname{Ad}_{W}\mathscr C(v_s)
                                                  -\mathcal R_2(F)\},\\
          W_{x+\hat i}&= e^{-F_i(x)} W_x e^{v_i(x)} .
 \end{split}                                                       \tag{555}
\]
第一式用 \(d_s^*F=0\)，\(W\) 在每面基点读取。对 \(\Delta f=d^* H\) 于三维半宽 \(r\) 的盒，中心有
\[
              |\nabla f|\le C r^{-1}\|f\|_\infty+
                                    C\log(2+r)\|H\|_\infty .
\]
确实先将 \(H\) 截到该盒并在全格减去势 \(\Delta^{-1}d^*H\)。由 (550) 同样的全格核界，该势及其梯度分别至多 \(Cr\|H\|_\infty,C\log(2+r)\|H\|_\infty\)。剩余调和部分用格截断乘积法，在半径固定倍 \(r\) 的环上将落在调和部分的差分分部移到核和截断，\(\nabla\Delta^{-1}\) 的 \(j\le2\) 阶差分为 \(O(r^{-2-j})\)，环上 \(O(r^3)\) 项合计给 \(Cr^{-1}\|f\|_\infty\)。这是 [MEAN (401)](../bulk-three63/MEAN.md) 的二阶三维版本。

为给出从 (555) 推 (554) 的常数，取稍小内盒 \(B\) 及
\[
     h_j(x)=(\operatorname{dist}_\infty(x,B^c)-c_0j)_+,\qquad
                        w_j=j!/(j+1)^2,\quad c_0\ge 2 .
\]
取 \(C_0\) 相对 \(C_2\) 充分大，使最内半盒中 \(h_k\ge cL\)。归纳对 \(j\le k\)
\[
    h_j^j|\nabla^j F|\le C_3 b B_0^j w_j,\qquad
    h_j^j|\nabla^j W|\le C_3 B_0^j w_j .
\]
只在 \(h_j>0\) 处计。常数 \(C_3\) 先支付零阶。已知至 \(j\)，取 \(h=h_{j+1}(x)\)。若 \(h\le C_4(j+1)\)，直接用 \(2^{j+1}\) 乘一致范数，再用阶乘下端。其余取 \(r=\lfloor h/(20(j+1))\rfloor\)。在此小盒计算 \(j\) 阶乘积差分，某因子分得 \(i\) 阶时，其基点离 \(x\) 至多 \(r+j-i+C_5\)，故 \(h_i\ge h-r-C_5\)，且
\((h/(h-r-C_5))^j\le C\)。固定局部位移 \(C_5\) 与解析展开次数无关。由
\(\sum_{i=0}^j\binom ji w_i w_{j-i}\le C w_j\)
重复卷积，含 \(m\) 个因子的乘积上端中至多多出 \(C^{m-1}\)。解析展开的 \(m\) 次系数绝对和亦至多 \(C^m\)，至少二次的余项从两份小因子开始，故级数一致可和。输入 \(v_s\) 的 \(j\) 阶及其一阶差分的 \(j\) 阶上端可写成 \(Ca B_0^j w_j h^{-j}\) 及 \(C(a/L) B_0^j w_j h^{-j}\)，选 \(B_0\) 大于固定底数即可。因此
\[
 \begin{split}
  |\nabla^j(\operatorname{Ad}_W\mathscr C(v_s)-\mathcal R_2(F))|
          &\le C(a/L+b^2)B_0^j w_j h^{-j},\\
   |\nabla^j(e^{-F_i}W e^{v_i}-W)|
          &\le C b B_0^j w_j h^{-j}.
 \end{split}
\]
\(W^{-1}=W^*\)，无关于逆的高阶分母。后一式给 \(j+1\) 阶 \(W\) 的归一上端 \(C L b B_0^j\)。前一式配合三维内估计、\((j+1)w_j/w_{j+1}\le4\)，给 \(F\) 的相应上端
\(C(b+\ell a+\ell L b^2)B_0^j\le C'b B_0^j\)，用 (551)。固定 \(B_0\) 足够大即闭合归纳，得到 (554)。

## 4　消去确定背景

在三维内盒的一个更小固定比例中心胞 \(D_*\) 中，分别对 \(F(v_s)\) 和 \(v_s\) 作离散 Newton 展开。先定足够小的胞比例，再取 \(C_2\) 足够大，最后固定 \(C_0\) 足够大。由 (554) 和 [MEAN (405)](../bulk-three63/MEAN.md) 的前差余项，次数 \(<k\) 的空间多项式能在每个方向上一致逼近至 \(\beta^{-12}\)。假定 \(w\) 支撑在 \(D_*\) 内，每个正边方向的基点标量权都消去次数 \(<k\) 的这些多项式。用 \(\|w\|_1\le C L^{3/2}\)，(553) 及上节的输入误差，即得
\[
 \begin{split}
   |E_\mu w\cdot A_s|+|E_\mu w\cdot F(A_s)|
                            &\le C L^{3/2}\ell^3/\beta,\\
 E_\mu\left||w\cdot F(A_s)|-|w\cdot A_s|\right|^2
       &\le C\{(La\ell)^2 L/\beta+L^3\ell^6/\beta^2\}
                                                   =o(L/(k\beta)).
 \end{split}                                                       \tag{556}
\]
第二式由 (552) 及第一式的均值差。末尾除以 \(L/(k\beta)\) 后两项分别为 \(O(\ell^{-1})\) 及 \(O(\ell^{-3})\)。所有常数可统一用于两张确定的内部时间片。这里四维固定墙给共同计算坐标，实际读取只用每张片上的标量振幅。
