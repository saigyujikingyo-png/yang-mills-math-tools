# 第 255 轮　任意色的相位界与所有半臂共用的一张图

2026-12-28，式号 CMP。[两基 ILC](math_tools/handoffs/2026-12-15/physical-interlace254/README.md) · [有质量的单墙 PCH](math_tools/handoffs/2026-12-15/physical-pinch255/README.md) · [有符号矩形 HNG](math_tools/handoffs/2026-12-15/physical-hinge255/README.md) · [独立检查](math_tools/handoffs/2026-12-15/physical-compass255/check.py) · [Lean 有限引理](math_tools/handoffs/2026-12-15/physical-compass255/Audit.lean)

上一轮的正锥原子给了第二份正交基。本轮把各类闭半臂观测**同时**放到同一张有限图上。即使单墙和所有固定宽矩形的低秩质量都消失，图仍给出下列限制。

1. 对每个图分量，所有菜单共用一个原列作为正型分母。用这列归一后，每一列的相位都落在不超过图顶点数的各阶单位根的凸包内。多个相位不能各自任意选分解，必须沿同一批带权有向圈合成。
2. 非平凡的单位模相位迫使同一批试验在可见支撑内逐根成组转动。多个同时饱和的相位给出有限阿贝尔群，群阶整除可见支撑上联合乘积的秩。计秩必须剔除零根，顶点数本身未必整除。未饱和时另有全部半臂共用的有限正型分解。

## 1　布局与原列

同一四维基本表示 \(SU(2)\) 各向同性 Wilson 裸史。正键为概率 Haar，反向取逆，各正面一次 \(\exp[-\beta(1-\operatorname{ReTr}U_p/2)]\)。保留时间键、点规、Gauss 普通全迹、全部重数、共同体积减法、指定支撑相。单位 \(u_j=2^ju_0\)，\((t,x,y,z)=(4,T,8,32)\)，每单位 \(k\) 格。普通全尾 S1 有界支的标准空间 \((4,8,32)\) 单位热概率 \(p_a\) 满足 \(X=1/\sum p_a^2=O(1),\ X\sum p_a(Xp_a-1)^2=O(1)\)。紧物理矩形的热迹上端、横传递的有限近首簇与平移沿用 [BU3–8、29](math_tools/handoffs/2026-12-15/physical-bulk201/README.md)、[ALS1](math_tools/handoffs/2026-12-15/physical-aliastight249/README.md)。先给有限物理几何、严格余量和有限菜单，在同一晚外盒及其充分细的相容格过原限，再升层，记星限。下述全部系数均在同一细化上取。横向重复及辅助长度在后。不用正峰或单片消失。

沿 \(x\) 的 \(r\) 根不交近首列为 \(e_i\)，两端同列封住固定有限横窗的真开段律为 \(q_i\)。每条时间臂按 \(0\) 到 \(2\) 对齐，两条镜面的共同原键可以双读。固定任意有限张闭臂实 Hilbert 单位球值词表，取其**复**线性组合 \(f,g\)，系数可为任意固定常数，词本身可逐格更换。对不同横窗可先补到同一窗，臂内反读 \(\mathscr R:t\mapsto2-t\) 后仍在词表内，必要时补入其像。写
\[
 m_i(f,g)=\lim_* E_{q_i}\langle f(U_+),g(U_-)\rangle,\qquad d_i(f)=m_i(f,f),
 \qquad d_i(\mathscr R f)=\overline{d_i(f)} .                                \tag{CMP1}
\]
内积首位共轭。不同目标 Hilbert 空间允许分开做表，共同使用下述矩阵。取 ILC25 的酉阵 \(U\)，由 ILC15、24–26，
\[
 R(f,g)=U^*\operatorname{diag}(m_i(f,g))U,\qquad
             R(f)=R(f,f)\text{ 逐项实非负}.                                   \tag{CMP2}
\]
每一有序对上的 \(R_{\alpha\beta}(\cdot,\cdot)\) 为正半定型，故复化也成立。所有 \(R(f)\) 正规且可交换，反读取转置。一般非负正规矩阵可有非实本征值，\(R(f)\) 不必为正半定矩阵。取常数词给 \(R(1)=I\)。

## 2　一个共同分母

在原子侧以所有 \(R(f)_{\alpha\beta}>0\) 建边，含转置。特定菜单或所有允许的菜单都可以用，后者图也只需有限个词见证。取连通分量 \(A\)，\(n=|A|\)。它包含在 ILC27 两基连通分量的原子侧。每一列侧指标 \(i\) 如满足 \(u_i=1_A U^* e_i\ne0\)，即称它出现在 \(A\)。同一列可以有多个出现位置。定义
\[
 D_A=\{i:u_i\ne0\},\quad
 \mu_i=\|u_i\|_2^2,\qquad \sum_{i\in D_A}\mu_i=n.                              \tag{CMP3}
\]
取有限见证的 \(R(f)+R(f)^\top\) 之和再加恒等。这一非负对称矩阵在 \(A\) 内有唯一正的单位首向量 \(h\)，首根简单。可由最大 Rayleigh 取绝对值、连通性与正交性直接证明。因全部矩阵及其转置都与它对易，
\[
 R(f)|_A\,h=R(f)^\top|_A\,h=d_0(f)h,\qquad d_0(f)\ge0 .                         \tag{CMP4}
\]
这里 0 确为一条**原列**的代号。各 \(u_i\) 为公共本征向量并张成 \(A\)，取与 \(h\) 内积非零的一条即可，故所有 \(f\) 共用。对 \(d_0(f)=0\)，由 \(h>0\) 知 \(R(f)|_A=0\)。对一般 \(f,g\) 以复极化得相同左右关系，系数是 \(m_0(f,g)\)。

把出现的列按全部 \(m_i(f,g)\) 相同分组，记其类型为 \(\nu\)。则
\[
                n_\nu(A)=\sum_{i\ {\rm 属}\ \nu}\mu_i
                    \in\mathbb Z_{\ge0},\qquad n_0(A)=1 .                    \tag{CMP5}
\]
这里 0 指刚才的分母类型。证明是所有有限个联合谱投影的迹，各类型可用一只有限菜单区分，分母的重数用见证和的简单性。部分列的 \(\mu_i\) 未必是整数。

## 3　联合相位与任意阶多边形

取 \(d_0(f)>0\)，把 \(A\) 上的矩阵按 \(h\) 改权，
\[
 P_{\alpha\beta}=\frac{R(f)_{\alpha\beta}h_\beta}{d_0(f)h_\alpha},
 \qquad\pi_\alpha=h_\alpha^2,\qquad
 z_i(\alpha)=\frac{u_i(\alpha)}{\sqrt{\mu_i}\,h_\alpha}.
                                                                            \tag{CMP6}
\]
这是平稳概率为 \(\pi\) 的随机矩阵，\(z_i\) 的 \(\pi\) 二范数一，\(Pz_i=\lambda_i z_i\)，\(\lambda_i=d_i(f)/d_0(f)\)。取全部出现列共用的守恒流 \(W_{\alpha\beta}=\pi_\alpha P_{\alpha\beta}\)，反复沿一条简单有向圈（可含一顶点自环）减去圈上最小权。每次消去至少一条边，得到
\[
 W=\sum_C y_C \mathbf1_{\text{圈 }C\text{ 的边}},\qquad
 y_C\ge0,\qquad \sum_{C\ni\alpha}y_C=\pi_\alpha .
\]
因而逐列**同时**有
\[
 \lambda_i=\sum_C y_C
       \sum_{j\bmod |C|}\exp(2\pi\mathrm i j/|C|)\,
       \left|\frac1{\sqrt{|C|}}\sum_{a=0}^{|C|-1}
          z_i(C_a)e^{-2\pi\mathrm i ja/|C|}\right|^2 .                         \tag{CMP7}
\]
这是圈上移位的离散 Fourier 展开，权和为一。特别
\[
 \boxed{\ \lambda_i\in{\rm conv}\bigcup_{p=1}^n\{z:z^p=1\}\ .\ }                \tag{CMP8}
\]
\(n=1\) 只剩 1，\(n=2\) 虚部为零。\(n\ge3\) 时有
\[
  |\Im d_i(f)|\tan(\pi/n)\le d_0(f)-\Re d_i(f).                              \tag{CMP9}
\]
这是在 1 相邻两条边的支撑线。还有其它角度的全部支撑线，逐 \(f\) 代入即可成为半臂型的矩阵序。三顶点给完整三角形，不必规定出现列按三类等分。若同一列在不同分量中出现，每张图分别检验，不能将不同的 \(d_0\) 平均后使用。

## 4　菜单空间上的共同正分解

前面只对单个 \(f\) 分圈。如果不同 \(f\) 都另选一组权，会丢掉结构。现在把真半臂复向量词用
\(m_0(f,g)\) 作内积，除零后完备化成 \(\mathcal H\)。可先取任意有限维菜单空间，再在所有有限菜单上使用同一套原子和同一分母。对每一个顶点 \(\alpha\)，
\[
  \langle f,N_{\alpha\beta}g\rangle
       =\frac{h_\beta}{h_\alpha} R_{\alpha\beta}(f,g),\qquad
  N_{\alpha\beta}\succeq0,\quad
  \sum_\beta N_{\alpha\beta}=I,\quad
  \sum_\alpha\pi_\alpha N_{\alpha\beta}=\pi_\beta I .                         \tag{CMP10}
\]
正性及行和保证每项都能下降到商空间，范数至多一。由 CMP6 选取使 \(|z_i(\alpha)|\) 最大的顶点，给出
\[
 \boxed{\quad m_i(f,g)=\langle f,D_i g\rangle,\qquad
 D_i=\sum_\beta \frac{z_i(\beta)}{z_i(\alpha)}N_{\alpha\beta},\qquad
                \|D_i\|\le1 .\quad}                                         \tag{CMP11}
\]
先对角后极化即可。末步由等距 \(f\mapsto(N_{\alpha\beta}^{1/2}f)_\beta\) 压缩模至多一的对角乘子。这里的 \(\alpha\) 对整个菜单固定，只有选哪一条原列才改变它。去掉最大化条件后，等式仍对每个 \(z_i(\alpha)\ne0\) 的顶点成立。尤其两列若共用最大点，这两只收缩有**同一**个至多 \(n\) 项的对角正规扩张。一般不能假定 \(D_i,D_j\) 对易。行和与列和也没有被分解成算子值的独立圈权。

### 4.1　可量化的反查

写 \(s=\max_\alpha |z_i(\alpha)|\)。逐点极化的本征关系以及 CMP10 给
\[
 \sum_{\alpha,\beta}\pi_\alpha
 \|N_{\alpha\beta}^{1/2}(z_i(\beta)f-z_i(\alpha)y)\|^2
 =\|f\|^2+\|y\|^2-2\Re\langle y,D_i f\rangle .                              \tag{CMP12}
\]
故在 \(y=D_i f\) 处精确等于 \(\|f\|^2-\|D_i f\|^2\)。在 \(\|f\|=1,\ y=\omega f,\ |\omega|=1\) 处则等于 \(2(1-\Re(\bar\omega\langle f,D_i f\rangle))\)。每条边和所有顶点同时受控。对任意一组预定禁边 \(\mathcal L\) 和间隔 \(d>0\)，若其中每条边都有
\(|z_i(\beta)-\omega z_i(\alpha)|\ge d\)，则
\[
 \sum_{(\alpha,\beta)\in\mathcal L}\pi_\alpha\langle f,N_{\alpha\beta}f\rangle
 \le 2(1-\Re(\bar\omega\langle f,D_i f\rangle))/d^2 .                          \tag{CMP13}
\]
这一读法不用估计点规势的大小。若坚持只取原列中可算的数值，对一张菜单的两方向 \(f,g\) 和任意 \(j\in D_A\)，可得
\[
 \begin{split}
 &\|f\|=\|g\|=1,\quad \omega,\omega'\in\mathbb T,\qquad
 h_{ij}=\sum_\alpha\pi_\alpha |z_j(\alpha)z_i(\alpha)|,\\
 &|\omega-\omega'| h_{ij}\,|\langle f,D_jg\rangle|\\
 &\hspace{4mm}\le
 \sqrt{2(1-\Re(\bar\omega\langle f,D_i f\rangle))}
 +\sqrt{2(1-\Re(\overline{\omega'}\langle g,D_i g\rangle))} .                   \tag{CMP14}
 \end{split}
\]
证明如下。固定 \(\alpha\)，按 \(R(f,g) z_j\) 的逐行本征式（在行和归一后），
\[
 (\omega-\omega')z_i(\alpha)z_j(\alpha)m_j(f,g)=
  \sum_\beta z_j(\beta)
   \big((\omega z_i(\alpha)-z_i(\beta))+(z_i(\beta)-\omega'z_i(\alpha))\big)
                                      \langle f,N_{\alpha\beta}g\rangle .
\]
逐行取模、以 \(\pi\) 平均。右边两组分别把差给 \(f,g\) 后用 Cauchy，第一组的另一个平方和正是
\(\sum_{\alpha,\beta}\pi_\alpha |z_j(\beta)|^2\langle g,N_{\alpha\beta}g\rangle=1\)，第二组换成 \(f\)。与 CMP12 配合即得。当 \(i=j\) 时系数正好是一。不要把 \(h_{ij}\) 直接改成二次均方根。

### 4.2　不用逐行常数的乘积式

还能将 CMP12 里的损失送到另一个原列。对某个 \(i\in D_A\) 任取单位 \(f\)，记 \(y=D_i f\)。在 \(\ell^2(A,\pi)\) 中令 \(P_\nu\) 为 CMP5 的联合谱投影（已经按 \(h\) 改权），定义
\[
    b_{ij,\nu}=\|P_\nu(z_i z_j)\|_\pi^2,
    \qquad c_{ij}=\sum_\nu b_{ij,\nu}
            =\sum_\alpha \pi_\alpha|z_i(\alpha)z_j(\alpha)|^2 .
\]
则在同一个半臂 Hilbert 空间内
\[
 \boxed{\quad
   \sum_\nu b_{ij,\nu}\,\|(D_\nu-D_jD_i)f\|^2
        \le\|z_j\|_\infty^2(1-\|D_i f\|^2).\quad}                           \tag{CMP15}
\]
若 \(c_{ij}=0\) 这里没有结论。证明对每一顶点把
\[
 T_\alpha=\sum_\beta z_j(\beta)N_{\alpha\beta}
                            (z_i(\beta)f-z_i(\alpha)y)
\]
看成一条向量。其第二项为 \(-z_i(\alpha)z_j(\alpha)D_jD_i f\)，第一项把 \(z_i z_j\) 正交展开后恰为
\(\sum_\nu (P_\nu(z_i z_j))(\alpha) D_\nu f\)。故
\(\sum_\alpha\pi_\alpha\|T_\alpha\|^2\) 即左端。逐行用 CMP11 的等距伴随，再用 CMP12 得上端。特别当 \(D_i\) 在一张子空间上等距时，每个 \(b_{ij,\nu}>0\) 都强制该子空间上的精确复合式。取 \(j=i\) 时 \(c_{ii}\ge1\)。这里不要求所测 \(f\) 是本征向量。

### 4.3　图检验与真底检验的区别

若 \(R(f)\) 在 \(A\) 上为一标量乘恒等，CMP10 给出 \(R(f,g)\) 逐行无非对角项，但对角仍可变化。它与建图的全部矩阵对易，沿任何非零边取值相同，所以在整个 \(A\) 上是标量。反过来，原子侧连通分量间如碰到同一原列，标量可由这条原列继续传递。因此若 \(d_i(f)\) 在每个 ILC27 分量相同，\(m_i(f,g)\) 也如此。这与 [TGL3](math_tools/handoffs/2026-12-15/physical-triptych253/README.md) 的真底法假设不同，后者另给一个能在两张真实对径片上实行的判决。

## 5　一批同时饱和的试验

限定到有限组 \(f_1,\ldots,f_b\)，每只 \(d_0>0\)。记 \(P_a=P(f_a)\) 为 CMP6 的随机矩阵。可在原图 \(A\) 内对这些矩阵及其转置的非零边**重新**分连通分量 \(B'\)。各分量都是闭的。固定一块，仍用限制并归一的 \(\pi\)。所有矩阵正规且交换（共用 \(\pi\) 内积），其联合谱向量为
\(\lambda=(\lambda_1,\ldots,\lambda_b)\)。有以下硬条件。

* 全部坐标均模一的联合特征值组 \(\Gamma\subset\mathbb T^b\) 构成有限阿贝尔群，每组重数一。其阶至多 \(|B'|\)。
* 任何联合谱向量与其逐坐标乘上 \(\Gamma\) 的结果等重。特别
\[
     |\Gamma|\ \big|\ \operatorname{rank}\prod_{a=1}^b P_a|_{B'} .             \tag{CMP16}
\]
若只看一个测试的阶 \(q\) 的相位，则 \(q\) 整除相应非零谱秩，需在相应连通分量计算。若在不止一块出现则各付一次。
* 对每一 \(a\)，可将其第二槽换成任意 \(g\)，同一相位共轭仍然成立。若联合外围群阶达到顶点数，则只用 \(\Gamma\) 的字符表就能写出这些矩阵。此时同一分量上的每个 \(P_a\) 都是置换，平稳权均匀。

**证明。** 设 \(w\) 为外围联合向量，\(\pi\) 二范数一。每个 \(a\) 都在条件 Jensen 中取等，故
\[
      P_a(\alpha,\beta)>0\quad\Longrightarrow\quad
                    w(\beta)=\lambda_a w(\alpha).                            \tag{CMP17}
\]
于是模恒一，由连通性知一个坐标定全表。点乘、共轭仍满足同式，群性与简单性成立。\(D_w\) 为逐点乘 \(w\)，便有 \(D_w^*P_a D_w=\lambda_a P_a\)。\(R(f_a,g)\) 的边集包含于 \(R(f_a)\) 的边集，故同样的共轭式成立。各非零坐标的联合谱向量在群下的轨道均满长，得 CMP16。

固定一点把各 \(w\) 的值选成一。逐点求值得到 \(\Gamma\) 的字符，在每条 \(a\) 边上乘以 \(\lambda\mapsto\lambda_a\)。因 \(\Gamma\) 嵌入这 \(b\) 个圆，坐标字符生成对偶群。或者直接对每个非平凡 \(w\) 使用与常数正交，有限 Fourier 反演给出每个字符类的总平稳质量都是 \(1/|\Gamma|\)。当顶点数等于群阶时每类只有一顶点，即得末项。

**整除陷阱。** 四点的三层循环，层大小 \(1,1,2\)。从每层等概率抽下一层的一点，平稳律给各层 \(1/3\)。在加权二范数下这是三循环直和一维零，正规，非零谱秩三，顶点四。换回原子坐标为非负正规矩阵。即使把三层循环的全部幂一起当作菜单也不能将 CMP16 的秩改成顶点数。

## 6　无固定列时整图要付两份

这一节取**全部**闭半臂实词及有限复线性组合。原子分量 \(A\) 和两基连通分量 \(D\) 不应混同。\(D\) 指 ILC27 的 \(D_0\)。只在其有限方块内取迹。反射 \(\sigma\) 在原子侧为置换 \(\zeta\)，有
\[
      R(\mathscr R f)=\zeta R(f)\zeta=R(f)^\top,\qquad
      |U_{i,\zeta\alpha}|=|U_{\sigma i,\alpha}|=|U_{i,\alpha}| .              \tag{CMP18}
\]
取见证和 \(H=I+\sum_f(R(f)+R(f)^\top)\)，只要覆到所有边即可。对整数 \(k\ge0\)，
\[
 \sum_{\alpha\in D}(H^k)_{\alpha,\zeta\alpha}
 =\operatorname{tr}(\zeta H^k|_D)
 =\sum_{i\in D:\,\sigma i=i}
       (1+2\sum_f\Re d_i(f))^k.                                              \tag{CMP19}
\]
若 \(\sigma\) 在 \(D\) 内无不动点，左边每一项都须为零。故**没有一个 \(A\) 等于 \(\zeta A\)**，否则最短路已有正项。两者对应的全部类型重数相同，因 CMP3 的 \(\mu_i\) 逐列相同。于是对任意闭半臂类型 \(\nu\)
\[
 \boxed{\quad
   |\{i\in D:m_i=\nu\}|=2\sum_{\{A,\zeta A\}\subset D} n_\nu(A)
       \quad(\operatorname{Fix}_D\sigma=\varnothing).
 \quad}                                                                      \tag{CMP20}
\]
每个无序对只计一次。这里相同指整个有界实 Hilbert 词族的所有交叉型相同。比「列的总数为偶」强。直接读法是 \(\sigma\) 只保证一个有向类型和反向类型等势，CMP20 强制**各类型自身**均为偶数。

还有按中心扇区的版本。若存在非负映射族 \(R(f)\) 的子族，均保持某一原子子集（及其补集），且该子集在 \(\zeta\) 下不变，则可限制在该子集检查 \(\operatorname{tr}(\zeta H^k)\)。特别地，令 \(U_c\) 如 ILC28。若子族各型在 \(i,\tau i\) 上相同，则 \(R(f)\) 在中心正负原子之间无边。中心负扇区的迹恰为
\[
 \tfrac12\sum_{i\in D}
       (\mathbf1_{\{\sigma i=i\}}-\mathbf1_{\{\sigma\tau i=i\}})
       (1+2\sum_f\Re d_i(f))^k .                                              \tag{CMP21}
\]
实际可取各插入共同漏掉一张时间翻层的有限菜单，或任意中心偶菜单。需要每个构成矩阵的型不变，仅只看几张实对角不足以代替复极化。若 \(\sigma\) 自由，ILC29 使第二项也空。更一般，只需这份带符号的有限谱测度为零，即强制中心负原子图内成对，故每个子族类型的中心负重数为偶。这里的重数是相应联合谱投影在中心负子空间内的迹。

### 6.1　方向与列数

若某个 \(m_i(f,g)\ne m_{\sigma i}(f,g)\)，可用复极化取 \(d_i(f)\) 非实。每个出现 \(i\) 的 \(A\) 至少有三点，含本类型、其共轭及一个正型分母。对无固定列的 \(D\) 得
\[
              |D|\ge6,\qquad
   \lambda_i\in{\rm conv}\bigcup_{p\le\lfloor |D|/2\rfloor}
                                      \{z:z^p=1\}.                            \tag{CMP22}
\]
当 \(|D|\le4\) 且无不动点，任意完整闭臂内积的反射差都为零。若 \(|D|=6\) 且仍能辨向，只能有一对三点图，三类型各二列，一型正半定，一对互为伴随。对该正型归一后，整个复数值域落在三次单位根的三角形中。没有要求 TRI1 的严格行列式条件，没有先假定出现等分三色。

### 6.2　一个可独立重算的六点等号表

令原列为 \((i,\pm)\)，\(i\in\mathbb Z/3\)，反射换 \((i,+)\) 和 \((-i,-)\)。原子记为 \((a,\pm)\)，反射同样换 \((a,+)\) 和 \((-a,-)\)。取 \(F_{ia}=e^{2\pi\mathrm i ia/3}/\sqrt3\)。置
\[
 U_{(i,\epsilon),(a,\delta)}
     =F_{ia}\,\frac{1+\mathrm i\epsilon\delta}{2},
                    \qquad \epsilon,\delta\in\{-1,1\}.                        \tag{CMP23}
\]
秩二因子酉且任一指标翻号即共轭，故满足 CMP18，全部六点连通。给 \((i,\epsilon)\)，取均匀三点 \(c\)，两臂报告 \(c,c+i\)。类型与 \(\epsilon\) 无关，恒等报告有正型。以字符作词得三次单位相位。换基后两张三点表分别给循环的非负自相关功率，全部 \(R(f)\) 逐元非负而无跨图边。令中心作用平凡。这个表只核对 ILC25、CMP2、CMP18–22 的等号，不是完整近首墙，不含四维原场或同史时间热迹。两臂相同值的事件不能给 \(\epsilon\) 作标记。

## 7　原折回与有界内积试验

现在另取 [RLY33–37](math_tools/handoffs/2026-12-15/physical-relay247/README.md) 的 [DAP10](math_tools/handoffs/2026-12-15/physical-arms204/README.md) 正峰、BU28 消失及相同的开段低事件。\(z_i\) 为单向低事件在列 \(i\) 下的概率，反向为 \(z_{\sigma i}\)。\(w=r^{-1}\sum_i z_i z_{\sigma i}\)。令 \(H\in[0,1]\) 为一个固定横窗的判决，假设它是**整条时间圆**上两闭半臂的内积，允许一致有界的 Hilbert 范数，允许两端同时读。有界总绝对系数的和可用直和，有限乘积可用张量积。以一致有界总费、或先定精度再付固定总费在各列平均一范数逼近的判决也可。写 \(a_i=\lim_*q_i(H)\)。
设 \(\mathscr N\) 是所有无反射固定列且大小 \(\le4\) 的 ILC27 分量的并，\(F\) 为所有反射固定列。则
\[
 \frac1r\sum_i a_i(2z_i-1)
           \le \sqrt w+\frac{r-|F|-|\mathscr N|}{2r}.                         \tag{CMP24}
\]
先对 \(F\) 和 \(\mathscr N\) 用 CMP22 的 \(a_i=a_{\sigma i}\)，每轨道用
\((z_i+z_{\sigma i}-1)_+\le\sqrt{z_i z_{\sigma i}}\)。其余二循环用
\((2x-1)_++(2y-1)_+\le1+2\sqrt{xy}\)。合并用一次 Cauchy 即得。若 \(H\) 还漏掉一条严格正宽的带，可对未能使用 CMP22 的列再与 [BR1](math_tools/handoffs/2026-12-15/physical-branch249/README.md) 的可动对数取小，不叠加上端。若 \(H\) 本身是原事件的低费近似且没有剩余可动列，\(w\to0\) 时原事件开段质量趋零。回到固定周长普通真圆还需原回程付费。

更直接，若 \(F=\varnothing,\ r\le4\)，\(w=0\) 且一只单向低事件的**平均开段概率**为 \(p>0\)，那么任意这样可逼近的 \(H\) 都满足
\[
               \frac1r\sum_i E_{q_i}|H-1_{\rm low}|\ge p                      \tag{CMP25}
\]
（取星下限）。按 Jensen 先取均值，再将每对 \(z_i,z_{\sigma i}\) 距同一个 \(a_i\) 的绝对值相加即可。即使 \(H\) 读完整时间圆，若每格它是固定秩的逐点有界分离表，两面数据可作公共变量，结论也适用。此处用 [STN43](math_tools/handoffs/2026-12-15/physical-stencil253/README.md) 同一有限秩分解，或逐公共取最大体积基至二倍，任意固定秩只付固定总费用。不能仅按给了一半输入后的均方秩替代这种逼近。

## 8　物理边界

[PCH](math_tools/handoffs/2026-12-15/physical-pinch255/README.md) 的有限阿贝尔群由真实墙的最高有贡献原子取得，另用了非零固定秩质量。CMP16 的群来自给定菜单的单位模相位。两者没有预设相同。[HNG](math_tools/handoffs/2026-12-15/physical-hinge255/README.md) 则要求分裂组的每一列在带侧墙的开矩形上抵抗有符号低秩替换。这几条限制不能相乘成一个实际的四维误差上端。

紧致 \(U(1)\) 与三色 Maxwell 的反射与平移也可满足抽象图条件。方盒 \(x=Y\) 的纵模 \(YE=2\pi\) 和固定 \(Y\) 后 \(x\to\infty\) 的零极限不可互代。四维共形窗口（含伴随 Banks–Zaks 与热边界 \(\mathcal N=4\)）没有被正锥几何单独剔除。固定 \(Z_c=1/T_c\) 的 Ising 解禁闭点不属于四轴同升的长盒族。未开生产链，未证明低温费用、指定相正隙或所有宽带试验合并。见[本轮审计](math_tools/handoffs/2026-12-15/physical-compass255/INPUT.md)。
