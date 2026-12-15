# 第 121 轮　半移热权在原格整圈的停留

本轮的判别只涉及普通圆、同一圆上一条平移缝和同盒的对径条件律。设 \(X\to\infty,\ L=\log X\)，保留普通 S1 的全尾条件和 [107 的原提取](math_tools/handoffs/2026-12-14/physical-mark107/README.md)。在有固定正下端的半移奇热权分支上，存在规变、平移均不变的单片事件，其普通概率趋于零，然而

* 每个原始时间层都落在该事件中的路径保留几乎全部半移奇热权。
* 这种整圈停留在普通正权原场下的概率至少为 \(c/X\)。缝的两种真实配分在该事件上的差能读回原奇热权。相对误差趋零。
* 事件直接由同一普通圆的对径片条件律定义。取用全部细格层，没有把固定组数的代表片当成整条路径。

这是对无严格初值分支的必要条件。它把原作用的待证输入压到一个稀有事件的连续停留概率或其换缝差。下文也给出相容的正半群对照。尚未证明四维 Wilson 路径会退出该事件。

## 1　实表、谱与可观测的事件

[同轮 H24–H42](math_tools/handoffs/2026-12-15/physical-side121/README.md) 的固定立方用任一轴作时间，物理周期 \(A>0\)，格步长 \(\Delta=A/n\)，\(n\) 偶。各轴均取偶格。用相同裸参数、全 Gauss 空间和共同的四维体积减法，写
\[
 W_t=e^{a_0t}K_t,\qquad K_t\phi_j=e^{-tw_j}\phi_j,\qquad
 w_j\ge0,\quad Z(A)=\operatorname{Tr} W_A=X+O(1),\quad |a_0|\le C.
 \tag{S1}
\]
这里的式号 S1 不改变 [普通 S1 费用条件](math_tools/handoffs/2026-12-15/physical-spectra116/RECORDS.md)。只用原整数步核 \(K_t\) 的逐点非负性、自伴、正半定和收缩性。原片底测度 \(dx\) 为 Haar。\(w_j=\infty\) 的零向量方向不计热迹。实取正交基，投影到三根半移的共同特征号。\(U_i\) 表示第 \(i\) 根切向半移，\(P_i=(I-U_i)/2\)。写 \(P_{\chi}\) 为三号的联合投影，\(\chi\ne0\) 表示至少一根为负。所有算子均在同一实际格上。先固定所需的有限物理表，逐外盒和细化取够晚的实际格，再让物理层增长。下列不等式中凡关于 \(n\) 的控制均无需指定细化速度。

给 \(X_0=x\) 后的真实对径片条件律 \(p_x\) 有密度 \(W_{A/2}(x,y)^2/W_A(x,x)\)。写
\[
 R(x)=\sum_{i=1}^3\int(\sqrt{p_x(y)}-\sqrt{p_x(U_i y)})^2dy
 =4\sum_i\frac{(P_iW_A)(x,x)}{W_A(x,x)},\qquad
 h(x)=\sqrt{W_A(x,x)/X}.
 \tag{S2}
\]
这里 \(U_i y\) 指对应的空间平移。等式由半时核逐元非负和卷积得出。普通片律 \(\pi(dx)=Xh^2dx/Z(A)\)。由 H37–H38 及固定时长短圆上界，
\[
 E_\pi\min(1,XR)\le C L^{-4/3},\quad
 \sum_{\chi\ne0}\operatorname{Tr}(P_\chi W_{A/2})\le C .
 \tag{S3}
\]
在 #107 (1) 无严格有限初值分支，\(M=\sum_{\chi\ne0}\operatorname{Tr}(P_\chi W_A)\ge c>0\)。分离这一下端和 S3 很重要，以下的绝对误差估计不需要下端。取
\[
 \mathcal B=\{XR>L^{-2/3}\},\qquad \pi(\mathcal B)\le C L^{-2/3}.
 \tag{S4}
\]
它在每个格上由一个未改作用的对径实验确定。用经验报告替代 \(p_x\) 需要另证误差，特别是阈值附近的误分类。

## 2　切去小振幅时只付原一步能量

令 \(K=K_\Delta\)，\({\cal E}(v)=\langle v,(I-K)v\rangle\)。对实 \(u,h\) 和 \(h\ge0,\epsilon>0\) 写
\[
 v=\operatorname{sgn}(u)(|u|-\epsilon h)_+ .
\]
有
\[
 \|u-v\|_2\le\epsilon\|h\|_2,\qquad
 \sqrt{{\cal E}(v)}\le\sqrt{{\cal E}(u)}+\epsilon\sqrt{{\cal E}(h)}.
 \tag{S5}
\]
在有限格用严格正的归一基态 \(\phi_0\)，把 \(u,h,v\) 同除 \(\phi_0\)。齐次性保留公式。此时能量恰为两点差平方对
\(K(x,y)\phi_0(x)\phi_0(y)\,dxdy/2\)
的积分。按两个参数分别用 Lipschitz 常数 \(1,\epsilon\)，再作三角不等式。这一步无需 \(\inf\phi_0\) 的统一下端。特别地，由向量范数的收缩性，
\[
 {\cal E}(h)\le X^{-1}\sum_j e^{A(a_0-w_j)}(1-e^{-\Delta w_j})
       \le C\Delta,\qquad \|h\|_2^2=Z(A)/X.
 \tag{S6}
\]
末步用 \(w e^{-Aw}\le C_Ae^{-Aw/2}\) 和同一半长迹界。这里要控制到单格步，固定正时长的能量上端本身不够。

对 \(w_j\le W\) 的任一 \(\chi\ne0\) 实单位向量 \(\phi_j\) 取
\[
 \epsilon=\tfrac12 L^{-1/3}e^{A(W-a_0)/2},\qquad
 v_j=\operatorname{sgn}(\phi_j)(|\phi_j|-\epsilon h)_+ .
 \tag{S7}
\]
按 S2 的非负对角展开，\(v_j\) 仅支撑在 \(\mathcal B\)，仍属原联合特征号，因为 \(h\) 不变。对 \(\epsilon\) 足够小，
\[
 \|v_j-\phi_j\|\le C\epsilon,\quad
 \frac{{\cal E}(v_j)}{\|v_j\|^2}
 \le\Delta\frac{(\sqrt{w_j}+C\epsilon)^2}{(1-C\epsilon)^2}.
 \tag{S8}
\]
把 \(P_\chi\) 直接作用在一条路径的概率密度上一般会产生负号。这里仅在算子空间选向量。

## 3　所有细格层同时保留

令 \(D\) 为乘以 \(1_{\mathcal B}\)，\(K_D=DKD\)，并写
\[
 M_\chi=e^{Aa_0}\operatorname{Tr}(P_\chi K^n),\qquad
 M_\chi^D=e^{Aa_0}\operatorname{Tr}(P_\chi K_D^n).
\]
对全部非平凡号有
\[
 \boxed{\quad 0\le M_\chi-M_\chi^D,\qquad
        \sum_{\chi\ne0}(M_\chi-M_\chi^D)\le C L^{-2/15} .\quad}       \tag{S9}
\]
非负性来自每个特征号空间内的正压缩和逐本征值比较。以下证另一方向。

令 \(W=4\log L/(15 A)\)，所有保留的非平凡号低能向量数记为 \(k\)。由 S3，
\[
 k\le C e^{AW/2},\qquad
 \sum_{\chi_j\ne0,\,w_j>W} e^{A(a_0-w_j)}\le C e^{-AW/2}.
 \tag{S10}
\]
由 S7 得 \(\epsilon=O(L^{-1/5})\)，且 \(\sqrt k\,\epsilon=O(L^{-2/15})\)。以 \(u_j=v_j/\|v_j\|\) 作列。列算子和原等距嵌入之差的 Hilbert–Schmidt 范数至多 \(C\sqrt k\,\epsilon\)，故同号列满足
\[
 \sum_{j:\chi_j=\chi,\,w_j\le W} u_j u_j^*
       \preceq (1+C\sqrt k\,\epsilon)^2 P_\chi .
 \tag{S11}
\]
这个修正防止重复支付不正交的重根。

按 S5–S8，保留 \(1-e^{-\Delta w_j}\) 原值，只有交叉与归一误差用 \(1-e^{-\Delta w_j}\le\Delta w_j\)，得
\[
 \langle u_j,K_D u_j\rangle\ge e^{-\Delta w_j}-C\Delta\epsilon(1+w_j).
\]
谱 Jensen 再用 \(s^n\) 在 \([0,1]\) 的 Lipschitz 常数 \(n\)，有
\[
 \langle u_j,K_D^n u_j\rangle
       \ge e^{-Aw_j}-C A\epsilon(1+w_j).                           \tag{S12}
\]
为避免按 \(k\) 次收取最高能误差，可取 \(n\) 足够大使 \(\Delta W\le1\)。在 \(\alpha=e^{-\Delta w_j}\) 处用 \(s^n\) 的切线，S12 右端误差可换成
\(C A\epsilon(1+w_j)e^{-Aw_j+\Delta w_j}\)。
同一实际格上求和后由 S3 得 \(O(\epsilon)\)。对 S11 乘 \(K_D^n\) 取迹，用 S10 即得 S9。只要求在当层固定的 \(W\) 后充分细化。

**两张原场的概率读数。** 令 \(\mathcal T\) 表示整圈每个原空间片都在 \(\mathcal B\)。对 \(g\) 为三根半移的任意组合，记 \(Z_g=\operatorname{Tr}(U_g W_A)\)，\(\Pr_g\) 为最后一缝按 \(g\) 周期粘合的真实原场。因 \(D\) 在每片都相同且平移不变，
\[
 Z_g\Pr_g(\mathcal T)=e^{Aa_0}\operatorname{Tr}(U_g K_D^n).
\]
设 \(Z=Z_0\)，\(\Pr=\Pr_0\)。有限群的特征和给出
\[
 \begin{aligned}
 0&\le(Z-Z_g)-[Z\Pr(\mathcal T)-Z_g\Pr_g(\mathcal T)]
   =2\sum_{\chi(g)=-1}(M_\chi-M_\chi^D)\le C L^{-2/15},\\
 \Pr(\mathcal T)&\ge\frac{\sum_{\chi\ne0} M_\chi^D}{Z}
    \ge\frac{M-C L^{-2/15}}{Z}.
 \end{aligned}                                                    \tag{S13}
\]
同一式对八个 \(g\) 同时成立。普通圆和扭转圆各用各自的分母。若 \(Z-Z_g\ge c\)，则
\[
 \Pr(\mathcal T)-\Pr_g(\mathcal T)
    =\frac{Z-Z_g}{Z}(1-\Pr_g(\mathcal T))+O(L^{-2/15}/X)
    =\frac{Z-Z_g}{Z}(1+o(1)).                                    \tag{S14}
\]
末步由 \(Z_g/Z=1-O(1/X)\)、\(Z_g\Pr_g(\mathcal T)\le Z\Pr(\mathcal T)\) 及 S4。这里使用整圈相同的限制。对任取一条路径，式中各个扭转的有符号差没有逐点正性。

## 4　两种更直接的待证命题

若不想测不同缝的归一，可以只用普通圆。在无严格有限初值分支，存在一根坐标半移使 \(Z-Z_g\ge c\)，且 \(X\Pr(\mathcal T)\ge c'\)。故下列任一输入都可排除此分支上的 \(X\to\infty\) 子列。

1. 在该子列的同一固定立方上，对 S4 事件证明 \(X\Pr(\mathcal T)\to0\)。还可把 \(\mathcal T\) 换成只要求任意一组预定时刻位于 \(\mathcal B\)，此时需要的上端更强。
2. 对三根坐标半移都证明 \(X|\Pr(\mathcal T)-\Pr_g(\mathcal T)|\to0\)。这个输入允许 \(\Pr(\mathcal T)\) 大于 \(1/X\)，检验两种闭合能否在同一个集合上给出相近概率即可。

这两项都不要求在每个角动量或每个低能根上单独检验。还有一个单步的等价能量障碍。若沿子列有界能量内存在半移奇根，则由 S8
\[
 \inf_{\substack{\|u\|=1,\ Du=u\\ P_i u=u\ {\rm for\ some}\ i}}
    \Delta^{-1}\langle u,(I-K)u\rangle\le C .                      \tag{S15}
\]
反之此下确界有界时，不加 \(D\) 的原奇空间同样有界，由 \(\Delta\downarrow0\) 即得有界能量奇根。用基态化转移书写 S15 时，外侧一律取零，仍保留越过边界的跳跃费用。只测集合内部的重抽速率不足。S15 的最优值和不加 \(D\) 的原奇空间最优值相差 \(o(1)\)，只要后者有界。分母是基态片律的平方范数，不能直接用 \(\pi\) 替换。

## 5　允许固定损失时，集合还能缩到多小

在 H40 的立方条件下记 \(B_0=b+1/X\)，\(b=u^4P(\infty,u,u,u)\) 一致有界。对任意固定 \(\eta>0\)，可以在真实对径实验中改用
\[
 y=\Lambda_\eta B_0,\qquad
 \mathcal B_\eta=\{XR>1/y\}.
\]
下列两项可同时成立，且仍然要求每一原格层进入集合。
\[
 \boxed{\quad
  \pi(\mathcal B_\eta)\le C_\eta
           \frac{B_0}{[\log(2+XB_0)]^{4/3}},\qquad
  \sum_{\chi\ne0}(M_\chi-M_\chi^{D_\eta})\le\eta .
 \quad}                                                         \tag{S16}
\]
其中 \(D_\eta=1_{\mathcal B_\eta}\)。若 \(Xb\) 有界，单片概率上端就是 \(C_\eta/X\)。此时在无严格初值分支取足够小的固定 \(\eta\)，普通圆给定起点已在集合后，整圈不离开的条件概率有固定正下端。

证明用 H41 的记号 \(a=(NW_A)(x,x),\ d=(EW_A)(x,x)/X\)，\(N\) 是全部非零动量投影。故 \(h^2=d+a/X,\ XR\le12a/h^2\)。取 \(\Lambda_\eta\ge1\)。对可用的 \(w\ge1\) 由 H41
\[
 \int\min\{a,h^2/y\}\le
   2\int\frac{a d}{y a+d}+\frac{\int a}{X y}
   \le C\left(\frac1w+\frac{e^{Cw^{3/4}}}{X y}\right).             \tag{S17}
\]
在 \(\mathcal B_\eta\) 内，\(h^2/y\le12\min\{a,h^2/y\}\)。取 \(w=w_0+c_1[\log(2+XB_0)]^{4/3}\)，先取足够大的固定 \(w_0\)，再取足够小的固定 \(c_1>0\)。与 H42 相同，\(w e^{Cw^{3/4}}\le C_{w_0} X B_0\)。再令 \(\Lambda_\eta\ge C_{w_0}\)。这给出概率上端。

能量部分取固定大 \(W\) 使 S10 的总尾小于 \(\eta/3\)。S7 的截断高度现在为 \(\epsilon=e^{A(W-a_0)/2}/(2\sqrt y)\)。它可以发散。对每个保留向量，由任一奇分量的对角展开，\(\phi_j^2\le e^{A(W-a_0)}a\)，故正确的截断误差为
\[
 \|\phi_j-v_j\|^2=\int\min(\phi_j^2,\epsilon^2h^2)
       \le C_W/w,\qquad
 \epsilon^2{\cal E}(h)\le C_W\Delta/\Lambda_\eta .                \tag{S18}
\]
第二项来自 H41 前所用的首指数上端和固定时刻割线。具体地，
\(X^{-1}\sum_j w_je^{A(a_0-w_j)}=a_0 Z(A)/X-Z'(A)/X\le C B_0\)。
因本段只保留有界个向量，S8–S12 中的列误差改为 \(C_W/\sqrt{w_0}\)，单格能量误差改为
\(C_W\Delta(w_0^{-1/2}+\Lambda_\eta^{-1/2})\) 即足。依次选 \(W,w_0,c_1,\Lambda_\eta\) 完成 S16。没有以 \(b\to0\) 代替 \(Xb=O(1)\)。

## 6　只需平均停留时的独立熵公式

在任一有限格取热谱概率 \(p_j=e^{A(a_0-w_j)}/Z\)，给定谱上任意概率 \(q\ll p\)，令 \(\nu=\sum q_j|\phi_j|^2 dx\)。普通路径律为 \(\mathbf P\)。存在一份作用在同一原场全部坐标上的 \(\mathbf Q\)，其每层片边缘均为 \(\nu\)，且
\[
                  D(\mathbf Q\Vert\mathbf P)\le D(q\Vert p).
 \tag{S19}
\]
右端无穷时只读作有限费用情形的极限描述，此处只需有限费用。对实连续片函数 \(f\)，普通圆矩母函数的分子为
\(\operatorname{Tr}(W_\Delta^{1/2} e^{f/n}W_\Delta^{1/2})^n\)。
正半根在算子意义使用，不假设半格转移有正密度。在 \(\phi_j\) 上先作幂 Jensen，再对 \(e^{f/n}\) 作 Jensen，得
\[
 \log E_{\mathbf P}\exp(n^{-1}\textstyle\sum_i f(X_i))
 \ \ge\ \log\sum_j p_j\exp(\langle f,\phi_j^2\rangle)
 \ \ge\ \int f\,d\nu-D(q\Vert p).                                \tag{S20}
\]
在紧的原格场空间上，将所有概率推到其平均片边缘，给每个边缘赋实现它的最小相对熵。这个函数凸且下半连续，由概率空间弱紧和相对熵的下半连续可得。其凸共轭就是 S20 左端，用有界连续函数的熵变分或直接指数倾斜验证。由凸分离反演即得平均边缘为 \(\nu\) 的实现。再平均整格时间平移，熵只降，所有单片边缘同时正确。

例如取 \(q\) 为热谱在非平凡号上的条件律，右端恰 \(\log(Z/M)\)。S19 没有给相邻两片的联合律，也不声称不同谱组的最优实现可按原权混合还原 \(\mathbf P\)。单靠 S19 和每层失误小，不能对随细化增长的 \(n\) 作并集。S13 用单格能量避开这一步。

## 7　正半群能容纳这种整圈停留

给 \(m+2\) 个状态同等底权。设 \(P\) 为常数投影，\(U\) 交换末两个状态，\(P_-=(I-U)/2\)。固定 \(\kappa>0\)，令 \(\delta=m^{-2}\)，取
\[
 K_t=P+e^{-\delta t}(I-P)+(e^{-(\delta+\kappa)t}-e^{-\delta t})P_- .
 \tag{S21}
\]
它对所有实 \(t>0\) 逐项严格正，谱为 \(1,e^{-\delta t}\) 重 \(m\)，另有 \(e^{-(\delta+\kappa)t}\)。\(X=m+O(1)\)，任一固定正时刻的半移奇热权趋于正数。取这一根交换作半移，另外两根为恒等。S4 最终正好选中末二点。对任意整数分层，唯一奇根在这两点内完全保留，故 S13 的换缝差无损。令 \(A=1\)，整圈停留的普通概率恰为
\[
 \frac{[e^{-\delta/n}+2(1-e^{-\delta/n})/(m+2)]^n
          +e^{-(\delta+\kappa)}}{1+m e^{-\delta}+e^{-(\delta+\kappa)}}
       \sim (1+e^{-\kappa})/X .                                   \tag{S22}
\]
这也说明从正半群、有限热矩和一次半移不能单独推出 S13 所需的反向上端。S21 没有几何换轴、原面作用和真实空间平移群。

## 8　对原四维问题的用途及限度

* 由 [118 C24–C27](math_tools/handoffs/2026-12-15/physical-cross118/README.md) 的计数量词，若全零动量近零根数无界，须在相应提取上有 \(X\to\infty\)，固定放大后得到 \(b\to0\) 的子列。此处仍须保留 S1、#107 同历史半移输入和它的无严格初值分支。S13 和 S16 给出该逃逸还需要的整圈事件。没有从计数推出 \(Xb\) 有界。
* [横带联合信息与同号筛选](math_tools/handoffs/2026-12-15/physical-side121/README.md) 还给出固定长宽比和对数长圆上的逐类平移判别。[两条正宽带的有界交换试验](math_tools/handoffs/2026-12-15/physical-loop121/README.md) 把热峰错位转成同一只普通圆上的读数。[两壁代数与绕向](math_tools/handoffs/2026-12-15/physical-algebra121/README.md) 检查将这些读数缩到小支撑时会丢掉哪些方向。三个试验的上端不能直接相加。
* 这里未假设阿贝尔或非阿贝尔相的低温规律。紧 \(U(1)\) 与三色 Maxwell 的纵向 \(2\pi/x\) 模在 \(x=Y\) 给 \(Y E=2\pi\)，固定 \(Y\) 后 \(x\to\infty\) 给零。形状固定的自由无质量谱不产生本文预设的增长 \(X\) 分支。S5、S19 本身对交换群也成立。不能据此排除光子。
* 固定无量纲形状的共形表可停在有界 \(X\)，这里没有用到能把 Banks–Zaks 或热边界 \(\mathcal N=4\) 排开的原作用估计。固定临界 \(Z_c\) 的三维 Ising 行为也不能由改变所有边长的立方子列排除。上面没有给这些对照中的任何一个添加正隙，亦未给原 Wilson 证明单尺度 32 门槛。实质进展是原格整圈条件 S13–S16。

## 9　复算

在本目录运行 `python3 -B check.py`。程序逐项核对非平凡基态下的截断、奇空间压缩、普通圆和半移圆的闭路求和、熵矩母下端和 S21。其余三目录各自的同名入口可独立运行。所有例子仅检查恒等式及适用边界，未估计真实四维费用。
