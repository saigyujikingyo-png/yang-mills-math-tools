# 裸电面交换子的指数率为 4，传播加权后的单边质量至多 \(48/\beta^2\)

普通四维各向同性 \(SU(2)\) Wilson，任意四个偶周期，均至少四。沿 y 传递，\(L=L_y=2k\)，横片上的正向 z 边记为 e，遍及全部 \(x,z,t\)。面读数为 yz 面半迹 p，作用因子为 \(e^{\beta p}\)。以下常数均与四个周期无关。两条主结论是
\[
 \boxed{\displaystyle
  c\,\beta^{-23/2}e^{4\beta} I
   \ \preceq\ W_{\rm tot}\ \preceq\
           C\,\beta^{15/2}e^{4\beta} I
                  \quad(\beta\text{ 充分大}),}                       \tag{1}
\]
\[
 \boxed{\displaystyle
       \int_{(0,1)} x\,dW_{ee}(x)\le48/\beta^2
                           \qquad(\beta\ge2).}                       \tag{2}
\]
这里 W 是下节定义的正矩阵测度，以小本征值除大本征值 \(x\) 编号，另一变量为 \(s=x+x^{-1}-2\)。\(W_{\rm tot}=\int dW=C^*_{-1}-C^*_1\)。式 (1) 给出**每个**系数方向的指数率，不能通过系数符号或投影法向动量消除。式 (2) 只控制对角和归一迹。两式相容，真实频率响应含 \(1/(s+u)\) 的衰减，大量裸质量可以被这项衰减消掉。

## 1　保留两侧磁权的单边公式

令 \(T=mK\Pi m\)，\(K\) 为单边核 \(e^{\beta u\cdot v}\) 的张量积，未除 Haar 均值。m 为磁权正平方根，\(\Pi\) 是规范投影。设 \(Z=\operatorname{Tr}T^L\)，\(B=T^k\)。球面归一面积测度记为 du，
\[
 c_0(b)=\int_{S^3} e^{b v\cdot u}du=\frac{2I_1(b)}b,\qquad
 c_0(b)\asymp (1+b)^{-3/2}e^b\quad (b\ge0).
\]
最后一式直接将 Haar 首坐标密度 \((2/\pi)\sqrt{1-p^2}\) 写成 \(1-p\) 的积分，限制 \(0\le1-p\le1/(1+b)\) 得下端，去掉上限得大 b 的上端。

第一片记 X，对径片记 A。固定 \(\xi=(X_{e^c},A)\)，让 \(u=X_e\) 变化。四个片内磁补路为单位四元数，和为 H，\(h=|H|\le4\)。有精确正混合
\[
 B(X,A)=C(\xi)e^{\beta H\cdot u/2}R_\xi(u),\qquad
 R_\xi(u)=\int_{S^3}e^{\beta b\cdot u}\,d\nu_\xi(b),                 \tag{3}
\]
其中 \(\nu_\xi\) 为概率。确实，正半臂上除了四张半磁面，只有从这条边出发的第一张 y 电面读 u。提取该电因子，把所有余变量的正积分归一即得 (3)。规范键可保留在补路 b 中。另一半臂由反射给相同的核。

单边电乘子 \(D_\beta\) 在 j 次球谐上为 \(D_j=j/\beta+I_{j+2}(\beta)/I_{j+1}(\beta)\)，等于单位四球中
\[
  (\Delta-\beta^2)w=0,\qquad w|_{S^3}=g,\qquad
                        D_\beta g=\beta^{-1}\partial_n w .
\]
例如在 j 次球谐上代入径向因子 \(I_{j+1}(\beta r)/(r I_{j+1}(\beta))\) 可验，见[单边边值问题](seed16-sources.md)。特别地 \(D_\beta e^{\beta b\cdot u}=(b\cdot u)e^{\beta b\cdot u}\) 对 \(|b|=1\) 成立。

令 \(E_e=m^{-1}D_\beta m\)，乘子只作用于 e。与 e 无关的磁权抵消。写
\[
 g_\xi(u)=e^{\beta H\cdot u}R_\xi(u),\quad
 D(\xi)=\int e^{\beta H\cdot u}R_\xi(u)^2du,\quad
 Q(\xi)=\int e^{-\beta H\cdot u}|D_\beta g_\xi(u)|^2du .
\]
逐点有
\[
 \frac{(E_eB)(X,A)}{B(X,A)}=\frac{D_\beta g_\xi(u)}{g_\xi(u)},\qquad
 \frac{(E_e^* B)(X,A)}{B(X,A)}
           =\frac{D_\beta R_\xi(u)}{R_\xi(u)}\in[-1,1] .           \tag{4}
\]
取 \(d\sigma=C(\xi)^2d\xi/\int C^2d\xi\)，则
\[
 \frac{\|E_e B\|_{\rm HS}^2}{Z}=\frac{\int Q\,d\sigma}{\int D\,d\sigma},
 \qquad
 (W_{\rm tot})_{ee}
          =\frac{\|E_e B\|_{\rm HS}^2-\|E_e^* B\|_{\rm HS}^2}{Z}.   \tag{5}
\]
两个平方差中第二项除 Z 至多 1。

这里补齐谱定义。令 \(J_e\) 是把 T 的 e 电核换为 \(p e^{\beta p}\) 所得的单步插入。电核在 j 次球谐上的本征值为 \(b_j=2I_{j+1}(\beta)/\beta\)，故 \(D_j=b'_j/b_j\)。各边的中心卷积与规范投影对易，在光滑规范不变函数上
\[
                   J_e=T E_e=E_e^*T.
\]
取实系数表 a，记 \(J=\sum a_e J_e,\ E=\sum a_e E_e\)。T 在物理空间的本征值记为 \(\lambda_i>0\)。定义
\[
 C_n^*(a)=Z^{-1}\sum_{i,j}\lambda_i^{L-n-1}\lambda_j^{n-1}|J_{ij}|^2 .
\]
对 \(1\le n<L\) 它就是原面组合在 y 距 n 的真实配对。对 \(n=-1,1\)，分别等于 \(\|EB\|_{\rm HS}^2/Z,\|E^*B\|_{\rm HS}^2/Z\)，从而给 (5)。有限盒的 B 有光滑核，m 及其倒数光滑有界，D 在球谐上的增长至多一次，故这两个平方均有限。\(n=0\) 的和由 Cauchy 得到。所有交换子迹都可按光滑本征向量上的二次型求和。

把 \(\lambda_i>\lambda_j\) 的两项合成 \(x^n+x^{L-n}\) 乘同一个正权 \(d\nu_a(x)\)，其中 \(x=\lambda_j/\lambda_i\)。定义
\[
      a^*dW(x)a=(x^{-1}-x)(1-x^L)d\nu_a(x).
\]
等能项在差中消失。于是
\[
 a^*W_{\rm tot}a=C_{-1}^*(a)-C_1^*(a)
     = Z^{-1}\operatorname{Tr}T^L[E^*,E].
\]
上式先对实系数极化，再将实对称矩阵复化。非零 y 圆频率 \(\theta\) 的几何和给出 \(C_0-C_0^*+\int dW/(s+u)\)，其中 \(u=2-2\cos\theta\)，\(C_0\) 为真正同层配对。这也说明本文归一与[前稿式 (7)](seed16-explore.md)一致。中心化或将 p 换为 \(p-1\)，只在 J 上加 T 的标量倍，不改变 W。

## 2　删同一个 z 切口上的面

记 \(Z_{\mathcal D}\) 为只删去面集 \(\mathcal D\) 中作用因子的配分。若这些面均跨同一 z 切口，则
\[
       Z_{\mathcal D}/Z\le c_0(\beta)^{-|\mathcal D|}.               \tag{6}
\]
此处把 z 当作传递轴。每张被删面是这个切口上不同电边的核，把其核除以 \(c_0(\beta)\) 后，在常数上本征值为 1，其他表示上本征值非负。因此归一卷积大于等于 Haar 投影。各边作张量积，顶点投影、两侧磁权作合同，余下 \(L_z-1\) 步是同一个正转移的幂。取迹得到 (6)。

删掉接触 e 的全部六张面，正好留下 \(\int C^2d\xi\)，因为 (3) 中四个片内面和两侧各一个电面都被移走。它们都跨同一 z 切口，故
\[
                      \int D\,d\sigma\ge c_0(\beta)^6.             \tag{7}
\]
另用[原面平均值的单切口证明](../../../../scalar/shear_four_link_midpoint.md)，\(E p\ge I_2(\beta)/I_1(\beta)\ge1-3/(2\beta)\)。后一式也可从 \(r=1-p\) 的密度 \(r^{1/2}e^{-\beta r}(2-r)_+^{1/2}\) 得到，最后的递减因子使均值不超过不带该因子的 \(3/(2\beta)\)。在真律下 \(4-h\le4-u\cdot H\)，从而
\[
  \mathcal G=\{h\ge4-12/\beta\},\qquad
                       \int_{\mathcal G} D\,d\sigma
                               \ge\tfrac12\int D\,d\sigma .         \tag{8}
\]
这一步只按真实两片律取概率。没有假设删六面后四根磁补路仍然高度对齐。

## 3　一个边界小球屏障给上端

若 \(|q|\le5\)，\(|a|=1\)，则
\[
 |D_\beta e^{\beta q\cdot u}|
        \le (72\exp(1)+5)\exp\{\beta(|q-a|+a\cdot u)\}.             \tag{9}
\]
固定边界点 u，记右边的指数为 M，即 \(M=e^{\beta(|q-a|+a\cdot u)}\)。令 \(G(x)=e^{\beta q\cdot x}\)，w 是 G 的边值解。平面解 \(e^{\beta(|q-a|+a\cdot x)}\) 在整球上界住 G，也由最大值原理上界住 w。在 \(|x-u|\le\beta^{-1}\) 内两者均至多 \(\exp(1)M\)。令 \(d=1-u\cdot x\)，
\[
    V(x)=12\beta d-6\beta^2 d^2+\beta^2|x-u|^2 .
\]
在单位球与小球的交中 \(0\le d\le1/\beta\)，V 非负，在小球边界至少为 1，且 \((\Delta-\beta^2)V\le-4\beta^2\)。因
\(|(\Delta-\beta^2)(w-G)|\le24\beta^2\exp(1)M\)，在两部分边界上比较后得
\(|w-G|\le6\exp(1)MV\)。在 u 沿内法线取差商，再加 G 自身导数，得 (9)。

对 (3) 中的每个 \(q=H+b\)，先取 \(a=H/h\)，h 为零时任取。由 \(|q-a|\le|h-1|+1\)，
\[
 Q(\xi)\le C\exp\{2\beta(|h-1|+1)\}\,c_0(\beta|2-h|)
            \le C\beta^{-3/2}e^{10\beta}\quad(\beta\ge2).           \tag{10}
\]
当 \(3\le h\le4\)，指数系数至多 \(2h+h-2=10\)，并有 \(|2-h|\ge1\)。当 \(0\le h\le3\)，指数系数至多 7。以 (7) 作分母得到对角上端 \(C\beta^{15/2}e^{4\beta}\)。

## 4　反向小帽给真实下端

现取 \(3\le h\le4\)，\(v=H/h\)。在 v 的反方向取光滑帽函数
\(\chi(u)=\varphi(\beta(1+v\cdot u))\)，其中 \(0\le\varphi\le1\)，在 \([0,1/2]\) 上为 1，在 \([1,\infty)\) 上为零。写 \(\mathcal A=\{1+v\cdot u\le1/\beta\}\)。有
\[
 \int\chi\,du\asymp|\mathcal A|\asymp\beta^{-3/2},\qquad
              \|D_\beta\chi\|_2\le C\beta^{-3/4}.                  \tag{11}
\]
首式为三球面积。次式用 \(D_j\le1+j/\beta\) 和帽上 \(|\nabla\chi|\le C\sqrt\beta\)。

**帽外的导数同号。** 令 w 为此边值的非负解。中心值由旋转对称及任一单位平面解校准，故
\[
                w(0)=\int\chi\,du/c_0(\beta)\ge c e^{-\beta}.
\]
在五维半径 \(1/\beta\) 的球内，\(w(x)\cos(\beta t)\) 是正调和函数。Poisson 核在半径一半以内与中心核之比至少 \((1-1/4)/(1+1/2)^5\)。所以 \(r_0=1/(2\beta)\) 上 \(w\ge c e^{-\beta}\)。在 \(r_0\le r\le1\) 用径向函数
\[
 V(r)=r^{-2}\sinh(\beta(1-r)),\quad
       (\Delta-\beta^2)V=\beta r^{-3}\cosh(\beta(1-r))>0 .
\]
因 \(V(r_0)\le C\beta^2 e^\beta\)，边界比较给 \(w\ge c\beta^{-2}e^{-2\beta}V\)。两者在帽外的球面均为零，沿内法线取差商得到
\[
           -D_\beta\chi(u)\ge c\beta^{-2}e^{-2\beta}
                       \qquad(u\notin\mathcal A).                  \tag{12}
\]

置 \(G_\xi=\int g_\xi du\)。由于 \(e^{-\beta}\le R_\xi\le e^\beta\)，有
\[
 G_\xi\ge e^{-\beta} c_0(\beta h)\ge c\beta^{-3/2}e^{(h-1)\beta},
 \qquad \sup_{\mathcal A}g_\xi\le e^4 e^{-(h-1)\beta}.
\]
由 (11)，帽内 \(\int_{\mathcal A}|D_\beta\chi|g_\xi\le C\beta^{-3/2}e^{-(h-1)\beta}\)，相对 (12) 乘 \(G_\xi\) 至多 \(C\beta^2 e^{-2(h-2)\beta}\)。帽内 \(g_\xi\) 质量也可忽略。因此对充分大的 \(\beta\)，用 \(D_\beta\) 自伴和加权 Cauchy，
\[
 \begin{split}
  c\beta^{-2}e^{-2\beta}G_\xi
   &\le -\int\chi D_\beta g_\xi\,du\\
   &\le Q(\xi)^{1/2}
        \left(\int\chi^2e^{\beta H\cdot u}du\right)^{1/2},\\
 Q(\xi)&\ge c\beta^{-5/2}e^{\beta(h-4)}G_\xi^2 .                  \tag{13}
 \end{split}
\]
末行用帽内积分至多 \(C\beta^{-3/2}e^{-h\beta}\)。正下端来自与磁补路方向相反的指数小概率区域。

在 (8) 的好集上 \(e^{\beta(h-4)}\ge e^{-12}\)，并且 \(D(\xi)\le e^\beta G_\xi\)。由 \(\sigma\) 是概率及 (7)–(8)，
\[
 \frac{\int Q\,d\sigma}{\int D\,d\sigma}
 \ge c\beta^{-5/2}e^{-2\beta}
                   \frac{(\int_{\mathcal G}D\,d\sigma)^2}{\int D\,d\sigma}
 \ge c\beta^{-23/2}e^{4\beta}.                                    \tag{14}
\]
式 (5) 中另一项至多 1，故对角指数率确为 4。

## 5　其他位置的交乘不能抵消

在 (9) 改取 \(a=b\)，对混合积分后由 (4) 得
\[
 \left|\frac{E_e B}{B}\right|
      \le C e^{\beta(h-H\cdot u)}
      \le C\exp\left(\beta\sum_{p\in\mathcal M_e}(1-p)\right) .     \tag{15}
\]
这里 \(\mathcal M_e\) 是四个磁面。两根不同正向 z 边若无共磁面，则 \([E_e^*,E_f]=[E_f^*,E_e]=0\)。各自只对本边施加中心乘子，两表共读的其他边上都是乘法。因此总质量交乘只有共磁面时才可能非零。此时两条边位于同一 z 切口，相应两张四面表共用恰好一面。以真实两片密度 \(B^2/Z\) 积分两份 (15)，共同一面第二份代价至多 \(e^{2\beta}\)，其余七份正好可用 (6)。加上伴随项至多 1，有
\[
 |(W_{\rm tot})_{ef}|\le 1+C e^{2\beta}
               [e^\beta/c_0(\beta)]^7\le C\beta^{21/2}e^{2\beta}.
\]
每行非对角至多四个。对称矩阵的绝对行和界、(10)、(14) 证明 (1)。该结论覆盖任意大盒上所有 z 边系数的线性组合。

## 6　一次传播后单边有多项式上端

把 p 换为 \(p-1\)，本节 \(C_n^*\) 均采用这一插入。令 \(P_{e,j}\) 为单边第 j 次球谐投影，
\[
 \mu_j=\frac{\operatorname{Tr}(mK\Pi P_{e,j}m T^{L-1})}Z,\qquad
                         \ell_j=j(j+2).
\]
因 K、\(\Pi\) 和 \(P_{e,j}\) 对易且都非负，\(\mu_j\) 是概率。由 \(J=T(E_e-I)\) 与同一谱式，在 \(n=0\) 有
\[
  C_0^*=\frac{\operatorname{Tr}(T^L(E_e-I)^2)}Z
       =\sum_j\mu_j(D_j-1)^2.                                      \tag{16}
\]
在后一迹里相邻两个 m 抵消，剩下变成单步核上的乘子平方。单边卷积本征值的阶乘尾允许再插入任意固定次的 \(\ell_j\)。

有 \(1-3/(2\beta)\le D_j\le\sqrt{1+\ell_j/\beta^2}\)。下端由 \(D_j\ge D_0\) 及第 2 节得到。确实 \(b_j/b_0=\prod_{r=1}^j I_{r+1}/I_r\)，每一个比值都是密度正比于 \(e^{\beta p}(1-p^2)^{r-1/2}\) 的均值，导数为方差。上端可在单位四球对实边值解 w 积分散度
\[
 \operatorname{div}\left[2(x\cdot\nabla w)\nabla w
             -x(|\nabla w|^2+\beta^2 w^2)\right]
                  =-2|\nabla w|^2-4\beta^2w^2 .
\]
边界通量为 \((\partial_n w)^2-|\nabla_{S^3}w|^2-\beta^2 w^2\)。取单次球谐即得。特别地
\[
       (D_j-1)^2\le \frac9{4\beta^2}+\frac{\ell_j^2}{4\beta^4}.
\]

令 \(Y=\beta(1-p)\)。单面耦合从 \(\beta\) 改为 \(\beta/2\)，按第 2 节同一转移下端对该耦合积分，得到 \(E e^{Y/2}\le2^{3/2}\)。其余面耦合保持原值，因为在该切口只需归一单边卷积随耦合递增的算子序。故 \(EY\le3/2,\ EY^2\le(16/e^2)2^{3/2}<25/4\)。令
\[
 q(p)=e^{-\beta p}(-\Delta_{S^3})e^{\beta p}
                    =3\beta p-\beta^2(1-p^2).
\]
把单边核换成 \((-\Delta_{S^3})^2e^{\beta p}\) 给出真实作用下的等式
\[
 \sum_j\mu_j\ell_j^2=
 E\{q^2+3p q'-(1-p^2)(q''+2\beta q')\}\le87\beta^2 .               \tag{17}
\]
三项绝对值依次由 \(\beta^2(3+2Y)^2,\ 10.5\beta^2,\ 16Y\beta^2\) 上控，期望常数之和至多 \(52+10.5+24\)。代回 (16) 得 \(C_0^*\le24/\beta^2\)。

最后逐谱对比较，
\[
 \int x\,dW_{ee}=\int(1-x^2)(1-x^L)d\nu_e,\qquad
 C_0^*-C_2^*=\int(1-x^2)(1-x^{L-2})d\nu_e .
\]
由于 \((1-x^L)/(1-x^{L-2})\le L/(L-2)\le2\)，又 \(C_2^*\ge0\)，式 (2) 得证。连同 (1)，对任意固定 \(0<\varepsilon<4\)，
\[
 \frac{W_{ee}\{x\ge e^{-(4-\varepsilon)\beta}\}}
      {(W_{\rm tot})_{ee}}
                    \le C\beta^{19/2} e^{-\varepsilon\beta}.         \tag{18}
\]
式 (18) 定量区分了裸逆一步总量和能传播到下一步的部分。加权后的正矩阵未必保留第 5 节的稀疏性，逐边估计不能直接推出其算子范数上端。以上结论只对 p 及其常数平移作出，未将指数障碍转给其他面函数。

## 7　离线复算及证据范围

在本目录用 Python 3 及 mpmath 运行 `python3 -B seed17-explore.py`。不需要原构型、外网或其他稿件。程序做三种核对。

* 在 (3) 的局部条件核取 \(H=(4-3/\beta)v\)，电补路在 \(v,-v\) 的概率为 \(2/3,1/3\)。令 \(p=v\cdot u\)，\(R=(2e^{\beta p}+e^{-\beta p})/3\)，\(Q_*=\int e^{\beta H\cdot u}|D_\beta R|^2\,du\)。算 \(A=(Q-Q_*)/D\)。先用 \(e^{bp}=c_0(b)\sum_{j\ge0}(j+1)I_{j+1}(b)\chi_j(p)/I_1(b)\) 展开，再用 \(\chi_i\chi_j=\sum_{r=0}^{\min(i,j)}\chi_{i+j-2r}\) 求交乘。负指数通过 \(\chi_j(-p)=(-1)^j\chi_j(p)\) 处理。提高截断阶及十进制精度各 17 后复算。
* 对单边 \(K_\beta\) 与另一个正核 \(K_{5\beta-3}\) 的收缩，分别用表示和与三球角积分计算 (17)，并列出 (16) 的值。
* 在四种圆长和三种转移比上用有理数核对 (2) 的逐对比较以及 \((x+x^{-1})\,dW=d(C_{-2}^*-C_2^*)\)。

| \(\beta\) | \(\log(A)/\beta\) | \(e^{-4\beta}A\) | \(Q_*/D\) | 单边收缩的 \(\beta^2 C_0^*\) |
|---:|---:|---:|---:|---:|
| 2 | 0.220881 | 0.000521793 | 0.66748 | 0.66158 |
| 4 | 1.429213 | 0.000034205 | 0.86609 | 0.83314 |
| 8 | 2.719819 | 0.000035661 | 0.93554 | 0.94913 |
| 16 | 3.365923 | 0.000039263 | 0.96826 | 1.01999 |
| 32 | 3.683698 | 0.000040198 | 0.98425 | 1.06005 |

本次五档重算的 A 相对差均小于 \(10^{-50}\)，(17) 两种算法的相对差均小于 \(10^{-60}\)。表中前几列与末列采用不同的局部模型。局部条件核的选择只检验积分与谱归一，未据此假定原 Wilson 补路的真实分布。四维原作用下的体积一致结论由第 1 至 6 节的证明给出。

## 附录　原半迹在严格中间时间谱带的共同下端

本附录改用[原面稿](../casimir-plane/RAW.md)的记号。P 是每个有限空间盒先取普通时间真空后的归一时间转移。令 \(D_y=(1-\tau_y^2)/2\)，
\[
 B=D_y(\beta p),\qquad F=D_y[\beta(1-p^2)-3p],\qquad
 R=D_y Y^2,\qquad Y=\beta(1-p).
\]
这里 B 表示源。对 \(A=B,F,R\) 写 \(f_A=\sum_{t\ge0}P^t A_{a_t}\)，\(a_t\) 为固定 y 起点处整张 \(x,z\) 平面的复系数。固定整数 \(m\ge0\) 和 \(0<\epsilon\le1\)，要求
\[
          \sum_{t\ge0}\|a_t\|_2^2\le1,\qquad
          \sum_{t=0}^m\|a_t\|_2^2\ge\epsilon .
\]
存在 \(L_*,0<\delta<1/2,\ c,C>0\)，只依赖 \(m,\epsilon\)。所有 \(\beta\ge2,\ L_y\ge L_*\) 及任意允许的 \(L_x,L_z\) 上，
\[
 \boxed{\qquad
 c\ \le\ \|\mathbf1_{[\delta,1-\delta]}(P)f_B\|
                  \ \le\ C .\qquad}                               \tag{19}
\]
不限制非零的 \(x,t\) 对数，无需 \(L_x\) 的额外增长条件。结论控制原半迹乘 \(\beta\) 后的**绝对**中段谱量。对未乘 \(\beta\) 的面差，右端和左端都要除以 \(\beta\)。

先处理大 \(\beta\)。由[一致前缀下端](../casimir-plane/UNIFORM.md)和[磁面逆半步](../casimir-plane/SECOND.md)，对充分大的 \(L_y\) 有
\[
        \|(I-P)f_F\|\ge b,\qquad
        \|f_F\|,\ \|P^{-1/2}f_F\|\le A
\]
其中 \(b>0,A<\infty\) 对所有耦合一致。逆半步在首项使用单片界，在余项写成 \(P^{1/2}\sum_{t\ge0}P^t F_{a_{t+1}}\)。若 \(\Pi_\delta=\mathbf1_{[\delta,1-\delta]}(P)\)，则
\[
 \|(I-\Pi_\delta)(I-P) f_F\|
              \le A(\sqrt\delta+\delta).
\]
低于 \(\delta\) 用逆半步，高于 \(1-\delta\) 用 \(I-P\)。选 \(\delta\) 使右端至多 \(b/2\)。

对应 R，[第二次逆移第 4 节](../casimir-plane/SECOND.md)的普通时间磁面差给 \(R^*(I-P)R\preceq C_R^2 I\)，因为 \(I-P\preceq P^{-1}-P\)。这一步只对单片权要求一致上端。对任意单位波 h 用 Cauchy，
\[
 \begin{split}
 |\langle h,(I-P)f_R\rangle|
 &\le C_R\left(\sum_{t\ge0}\|(I-P)^{1/2}P^t h\|^2\right)^{1/2}
       \left(\sum_{t\ge0}\|a_t\|^2\right)^{1/2}
 \le C_R ,
 \end{split}
\]
因为 \(\sum_{t\ge0}(1-\lambda)\lambda^{2t}\le1\) 在 \([0,1]\) 上成立。可先用有限表，继以此界延拓。由精确等式 \((2+3/\beta)B=-F-R/\beta\)，当 \(\beta\ge\max(2,4C_R/b)\) 时，
\[
 \frac b{14}\le\|\Pi_\delta(I-P)f_B\|
                      \le \tfrac12(A+C_R/\beta).
\]
谱带上 \(I-P\) 的乘子在 \([\delta,1]\)，所以 (19) 成立。

在余下的紧耦合区间 \([2,\beta_0]\)，[上一轮平面稿第 3 至 4 节](../line-transfer/PLANE.md)对 B 本身给出 \(\|f_B\|\)、\(\|P^{-1/2}f_B\|\) 的一致上端及 \(\|(I-P)f_B\|\) 的正下端。为说明一致性，字符见证只需 \(j<\lceil16\beta_0\rceil\) 这一有限表。[删面估计](seed16-explore.md)在各个 \(\lceil16\beta\rceil\) 的分段上给正下端，由显式公式可对有限分段取共同下端。插值所需节点数对固定首系数下限有共同上端。因此若 \(L_y\to\infty\) 而一列波趋零，即使 \(\beta\) 在此区间内变化，首层依然必须趋零。逆半步上端也对该区间一致，逐次移过 m 层，再用于一次差分系数即可。最后对 B 重复上述两端截断，将两段的 \(\delta\) 取较小者。谱带扩大后的上端仍由 \(\delta^{-1}\|(I-P)f_B\|\) 控制。

按格步能量 \(E=-\log P\)，这个带是 \([-\log(1-\delta),-\log\delta]\)。它与两端都保持固定距离。式 (19) 没有给 \(\|f_B\|\) 的全平面耦合一致上端，不能排除靠近 \(P=1\) 的额外大权重，也没有将格步能量带解释成固定物理能量带。
