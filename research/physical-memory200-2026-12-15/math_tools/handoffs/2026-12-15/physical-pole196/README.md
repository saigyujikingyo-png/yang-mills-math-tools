# 第 196 轮 EX　长柱的正首模实际占用和保留下来的原号

2026-12-20。式号 EPO。接 [IW2–17](../physical-interface190/README.md)、[ESP3–20、25–41](../physical-spine195/README.md)、[NF7–11](../physical-facade191/README.md)。研究普通 S1 全尾下，能在双厚室中辨别的一次变号权 \(W\)。

**结果。** 可在一格时间内先指定一件局部坏事，在整个长圆的每个小格中反复剔除。沿两个方向都用反射成对的真实权。长时的指数改由筛后普通核的最大根支付，连磁缝和镜移都无需新的磁首指数输入。短时费用有两种读法。

* 只付普通的二、三、四步迹二差，压住原号的实际存活权，见 EPO6、19–26。允许剔除很多原号。系数仍是普通单位圆上的同一 \(a_i\)。两段换位的空隙保留原权。
* 只用原单位圆上这件坏事的概率，便可压住原来的 \(W\)。其中特别有用的选择，只看一个普通空间截面上高于正阈值的有限个根，把这些根在一份局部记录上的实际质量与原号比较。若 \(W\) 达正幂，必有一根严格正的指数，其开段在这份记录上能和许多原号重叠。无须假定最高指数趋零。精确的幂、号数和不含原最高指数的上端见 EPO31–38。

**可以直接按原号的命中率付费。** 在单张时间片上，令高于 \(\tau\) 的原正模平方律几乎全落入一件事。若除 \(X^{o(1)}\) 个号外，各原号看见它的概率至多 \(X^{-\beta}\)，任意固定 \(\beta>0\) 都够用。对每个固定正阈值有此性质就给 \(W=X^{o(1)}\)。关键是固定次数的分离复测，只在全命中时拒绝。反向的单根、同一批行的必要矩条件见 EPO54–62。EPO63 把矩换回普通圆的共同事件，EPO64 直接延长 ESP 的辅助柱。

同样的办法可在 ESP4 中令 \(U^2\) 增至 \(R U\)，\(U=\log W\)。这里只检验**一个**窄截面的正根。筛选须避开最后回原圆的小矩形。EPO39–46 给条件与长柱核算。本文没有证明实际 Wilson 史上正模的局部占用足够集中，未排除无界支。

## 一　几何、原号和反射

沿[共同输入](../physical-stride168/INPUT.md)。四维基本表示 \(SU(2)\) 纯 Wilson，正边底为概率 Haar，负向取逆，基本正面各一次，\(\Re\) 为基本半迹。保留同一裸历史、指定相、共同四体积减法、完整 Gauss 谱、重数、动量和通量。\(u_n=2^n u_0\)，在空间 \(u_n(4,8,32)\) 取首根归零的完整热迹 \(K_n\)。普通方圆 \(La_{\rm lat}=16u_n\)，每周记一。假设普通 S1 全尾，沿下列子列，
\[
 P(dU)=Z_P^{-1}\exp(\beta\textstyle\sum_p\Re U_p)\prod_e dU_e,\qquad
 X=K_n(1)^2/K_n(2)\to\infty,\qquad
 X\{K_n(1)K_n(3)/K_n(2)^2-1\}=O(1).
 \tag{EPO1}
\]
\(T=(Z_0,Z_{1/8})\)，\(i=F_t(T)\) 为 [SS12–13](../physical-sheet186/JUMP.md) 的两片硬号，\(P_i=P(\cdot\mid F_t=i)\)。\(g\) 为同一空间平坦中心，\(C_g\) 为相应片对合。\(a_i=a_{gi}\) 是 [SS21–27](../physical-sheet186/RATES.md) 的一次变号真权，固定号处置零，\(\sum a_i^2\le C\)。按 [NT4](../physical-transfer188/README.md) 删先验低于 \(c/X\) 的号和搭档，再删秩例外和搭档，合计只费 \(O(1)\) 权。下文的无权和在正常号上。最后补回时上端加常数。

内室 \(Y\) 及严格外框同 [SP2–3](../physical-split193/README.md)，在 \(0<t<1/8\) 内，沿 \(t,x\) 宽均严格小于 \(1/16\)，可绕满 \(y,z\)。原边计两端，截口标架随报告同移。TV 为事件上确界，变差范数为绝对质量。固定 \(0<\delta\le1\)，写
\[
 \sigma_i=P_i^Y,\quad d_i={\rm TV}(\sigma_i,\sigma_{gi}),\quad
 W=\sum_{d_i\ge\delta}a_i\le C\sqrt X,\qquad S=1+\log(2+X).
 \tag{EPO2}
\]
全稿的 \(W=X^{o(1)}\) 作为上端使用，精确含义是 \(\log(1+W)=o(\log X)\)，也允许 \(W=0\)。只翻 \(x\) 时可把截口放在室外，故下文取 \(\ell=g+g_x x\ne0\)。

**一格。** 取固定有理时间步 \(d\)，使一格时间能包住 \(Y\)，有两端余隙，且整格可置于 \(T\) 两片之间。第七节及 EPO64 另取 \(d=1\)。设 \(r=1/N\)，\(N\ge2\) 固定整数。取 \(1\le m<N\)，\(v=mr,\ q=1-v\)。\(Y\) 的 \(x\) 投影可放在 \(m\) 格内，留正距。把 \(d\times r\) 格在两轴各对半，取左下四分格**严格内部**一只固定支撑 \(\mathcal P\)，绕满 \(y,z\)。取其上任意点规不变、两旁向中心不变的可测事件 \(F\)。在本格另三个四分格照镜像读，反向键取逆。每份不发生 \(F\) 才通过。各格同向重复。允许用闭合支撑的等变商，亦可取一张切片。取 \(N=8,m=1,d<1/8\) 足够接近 \(1/8\)，则 \(\mathcal P\) 的两宽都可超过内室的两宽。各反射和格缝留足固定正隙。所有背板上的电、磁截口沿未读格缝放置。

在空间 \(s,1,1\) 上，\(s/r\) 为正整数，记普通单步为 \(B_s=\mathsf W_d^{(s,1,1)}\)，共同减法。带上整排筛选的单步记为 \(M_s\)。在 \(t\) 读法的静态磁面 \(x\ell\) 下加上标 \(\mu\)。在 \(s=1\) 时常略下标。两种核均用原来平分的端片权。定义
\[
 \begin{split}
 D_s&=\log^+\|M_s\|,\qquad D=D_q+vD_1,\\
 J_s&=1+\operatorname{Tr}(M_s^2-2M_s^3+M_s^4),\quad
 J=\max(J_q,J_1),\qquad K=1+X P(F).
 \end{split}
 \tag{EPO3}
\]
\(P(F)\) 在普通单位圆读一份。若核为零，\(\log^+0=0\)。\(D_s\) 已按一步计。角标 \(s\) 总是空间周长。格可有零权，在须作条件化处先将每个拒绝因子从零改为任意小正数，或只在实得支撑上取条件律。

每个有限物理前缀先定所有几何、正余量、精度、分母和所需的有限步数菜单，再在充分晚参考外盒上取充分细相容偶格。先加细、扩盒，后增长物理层。辅助圆沿原格整数复制，同一四体积扣除。可预排至 \(C_\delta S\) 及第七节的整数上端。筛选可依本格的真实谱与概率表确定，所有短时比较均对测试一致。另有对固定格的最大根判断，只取该格正算子的整数幂，不外推任何紧形状的近似。共同减法和 SS1 调平每单位指数差 \(O(X^{-1})\)，只在固定短步换一次，用 [G3](../physical-group120/README.md) 和 [PE4–5](../physical-pressure137/README.md)。

### 两种上端

记 \(E\) 为覆盖整个 \(x\) 周的这一排通过。\(E\) 与 \(Y\) 在同一时间格上读。令
\[
 \theta_i=P_i(E,Y\in\cdot),\quad s_i=\theta_i(1),\quad
 \bar\sigma_i=\theta_i/s_i,\qquad \bar d_i={\rm TV}(\bar\sigma_i,\bar\sigma_{gi}).
 \tag{EPO4}
\]
\(s_i=s_{gi}\)，拒尽时填同一中心不变行。定义 \(\phi(t)=((1+t)\log(1+t)+(1-t)\log(1-t))/2\)。任取 \(k\ge1\)，\(0\le b_i\le a_i s_i^{k+1}\)，\(H_b\) 为按 \(b_i\) 归一后的熵，\(L_b=\sum b_i>0\)。则
\[
 \frac1{L_b}\sum b_i\phi(\bar d_i)
 \le \frac{H_b}k+
 \log\left(1+\sqrt{\frac{C J(1+k)^2 e^{kD}}{L_b}}\right).
 \tag{EPO5}
\]
取 \(k=\lceil C_\delta S\rceil\)，常数足够大，
\[
 \boxed{\begin{split}
 \sum_{\bar d_i\ge\delta/2}a_i s_i^{k+1}&\le C_\delta J k^2 e^{kD},\\
 W&\le C_\delta J k^2 e^{kD}
                +C_\delta k\sum_{d_i\ge\delta}a_i(1-s_i)
       \ \le C_\delta K k^2 e^{kD}.
 \end{split}}
 \tag{EPO6}
\]
允许掩去很多不相干的号。前一个上端不按所有被拒号的总数收费。第三节到第五节证明。单片或两次分离后才拒绝的筛法有一次 \(k\) 版本，见 EPO30。

## 二　普通最大根和两向筛选的真实比较

### 2.1　换轴时的范数

以 \(x\) 作时间，格宽 \(r\)，长时间周 \(nd\) 作为切向周长。令 \(S_n\) 为带全部筛选的一步 \(x\) 核。允许其中若干整排完全不筛，记所得为 \(S_{\rm pat}\)。因每格在中线两侧反射成对，沿 \(x,t\) 两种读法的核都是一半核和其伴随的积。普通和下文静态磁核均为正半定、逐点非负。磁代表放在切向格缝，反射不切开磁面，平分端片不变。筛选远离格缝，故在 \(x\) 读法与 \(C_t,C_\ell\) 交换，在 \(t\) 读法与 \(C_x,C_\ell\) 交换。逐点 \(0\le M_s(u,u')\le B_s(u,u')\)，因此 \(\|M_s\|\le\|B_s\|\)，此处不用算子序。

对于任何 \(n\ge1,\ p=s/r\)，
\[
 \begin{split}
 \operatorname{Tr}M_s^n&=\operatorname{Tr} S_n^p,\qquad
 \operatorname{Tr}[(M_s^\mu)^n]=\operatorname{Tr} S_n^p C_\ell
                    \le\operatorname{Tr} S_n^p,\\
 \|M_s^\mu\|&\le\|M_s\|,\qquad
     D_{s'}/s'\le D_s/s\quad(s'\ge s).
 \end{split}
 \tag{EPO7}
\]
取 \(n\) 次根即给磁比较。末式先用 \(S_n\) 的非负根在 \(\ell^{p'}\) 的范数不大于在 \(\ell^p\) 的范数，再取 \(n\) 次根。因此 \(D_1\le D\le D_q/q\)。

若有 \(a\) 排筛选、\(c\) 排原权，且 \(c\) 为有界常数，沿 \(x\) 读无背景或静态磁 \(t\ell\)，则
\[
                  \|S_{\rm pat}\|\le C e^{a D_1/N}.
 \tag{EPO8}
\]
先取普通，固定格上取任意大 \(p\ge N\)。将 \(\operatorname{Tr} S_{\rm pat}^p\) 沿 \(t\) 读成 \(M_{pr},B_{pr}\) 组成的字。\(c>0\) 时，留一个 \(B_{pr}\) 付迹，余下 \(c-1\) 个按范数付，筛选排用 EPO7。\(c=0\) 时留一个 \(M_{pr}\) 付迹，迹不超过 \(\operatorname{Tr} B_{pr}\)。沿 \(x\) 取 \(p\) 次根再送 \(p\to\infty\)，\(\operatorname{Tr} B_{pr}\) 的根趋于无筛选、切向周 \(d\) 的一步 \(x\) 范数，紧形状有界。其余固定个 \(B_{pr}\) 的范数同样用无筛选的 EPO7。若沿 \(x\) 有磁面 \(t\ell\)，沿 \(t\) 看只多末端 \(C_\ell\)，去掉时用逐点支配或同一迹范数上端。以上比较不含 \(X^{1/N}\)。

### 2.2　普通短时费用

一份 \(F\) 在任一固定 \(s\) 与固定时间周长 \(a\) 的普通未归一质量都至多 \(C K\)，只需 \(F\) 在两向放下后各余固定正距。先只改一轴。沿该轴包住记录的长 \(z\) 段限于 \(F\) 的核为 \(H\)，原核记作 \(G_z\)。令 \(L=\operatorname{Tr}(H G_z)\)。则
\[
 \|H\|_{\rm HS}^2\le L,\qquad
 |\operatorname{Tr}(H G_w)-L|\le C_w\sqrt L\qquad(w>0).
 \tag{EPO9}
\]
首式用 \(0\le H\le G_z\) 逐点及对称性，后式因 G3 给
\(\|G_w-G_z\|_{\rm HS}^2=O(1)\)。先在原补长解出 \(L\le C(1+\operatorname{Tr} H G_w)\)，再往任一固定补长走。在第二根轴上重复，反射用原律不变性。于是
\[
 \|B_s-M_s\|_{\rm HS}^2\le\operatorname{Tr}[(B_s-M_s)B_s]\le C K,
 \quad 1\le J_s\le C K,\qquad
 \sum_i(1-s_i)^2\le C K.
 \tag{EPO10}
\]
第一项按一次拒绝的有限并。第二项用 \(J_s-1=\|M_s^2-M_s\|_{\rm HS}^2\)，先换到 \(B_s\) 再用 G3。末项由 NT4 在普通原律上求和，每号拒绝概率平方不超过自身。

在 \(s=1,\ d<1/8\) 还有
\[
            J_1\asymp 1+\sum_i s_i^2(1-s_i)^2 .
 \tag{EPO11}
\]
取 SS26 的 \(V e_i=f_i\ge0\) 和 \(K_0=VV^*\)。任一固定正步 \(z\) 有 \(\|\mathsf W_z-K_0\|_{\rm HS}\le C\)。\(M\) 两头留有固定原隙，把两翼外各乘一个 \(K_0\) 所改的 HS 范数为常数，因 \(\|(I-K_0)\mathsf W_z\|_{\rm HS}\le C\)。\(V^*MV\) 的非对角项逐点受 \(V^*BV\) 支配，后者去对角的 HS 范数有界。对角元与 \(s_i\) 差的平方和有界，用 [NW18](../physical-weld187/README.md) 对整格上的通过事件。故 \(M=V\operatorname{diag}(s_i)V^*+O_{\rm HS}(1)\)。平方时用 \(\|V^*V-I\|_{\rm HS}\le C\)，再用同一 Gram 估计比较两边的 HS 范数，即得 EPO11。\(J_q\) 在 EPO6 中仍用其自己的三份普通迹。

## 三　整柱磁缝只付普通短迹的差

在共同开口 \(q\) 的 \(x\) 弧中比较 \(tg,t\ell,t\ell+x\ell\) 三种背景。沿 \(t\) 读时，按次序是普通加 \(C_g\)、普通加 \(C_\ell\)、静态磁 \(\mu=x\ell\) 加 \(C_\ell\)。还会用 \(\mu\) 不插电缝。以下所有原权整排数 \(c\) 有固定上端。各次比较覆盖同一份筛选图案，恰好把 \(x\) 开口截成 \(q/r\) 个完整格。固定步数时，沿 [NW8–11](../physical-weld187/README.md) 改背景只费 \(O(1)\)。理由是通过事件本身至多一，沿每根要改缝的方向均能在格界留固定长开隙，改缝时其余位置的读数标架相同。这里对 \(x\) 周为 \(q\) 的小圆也适用。具体地
\[
 \begin{split}
 |\operatorname{Tr}[(M_s^\mu)^l]-\operatorname{Tr} C_\ell M_s^l|
          &\le C\quad(l=2,3,4),\\
 \|(M_s^\mu)^2-M_s^\mu\|_{\rm HS}^2
          &\le J_s+C .
 \end{split}
 \tag{EPO12}
\]
首式把 \(x\ell\) 经 \(t\ell+x\ell\) 改为 \(t\ell\)。相加后第二行用 \(M_s^2(I-M_s)^2\) 的正性。无需给磁圆上一件坏事的概率。下文 \(s=1,q\)。

对普通或磁，暂记 \(M_s\) 为 \(A\)，未筛的 \(B_s\) 为 \(B'\)。取 \(R=e^{D_s}\)。对于 \(n\ge2\)，
\[
 \begin{split}
 A^n&=A^2+(n-2)(A^3-A^2)
      +(A^2-A)^2\sum_{l=0}^{n-4}(n-3-l)A^l,\\
 \|A^n-A^2-(n-2)(A^3-A^2)\|_1&\le C J_s n^2 R^n .
 \end{split}
 \tag{EPO13}
\]
空和为零，\(\|\cdot\|_1\) 表迹范数。此处留下 \(A^2\) 付两个 HS，负高能端无需算 \(\|I-A\|_{\rm HS}\)。

有两段筛选时，先用一个迹恒等式。令 \(Z\) 为上面的电闭合或恒等，\(A_1',A_2'\) 为 \(A\) 的两个正整数幂，\(B_1',B_2'\) 为 \(B'\) 的两个固定正整数幂。它们都与 \(Z\) 交换。则
\[
 \begin{split}
 &\operatorname{Tr}Z(A_1' B_1' A_2' B_2'-A_1'A_2'B_1'B_2')
       =\tfrac12\operatorname{Tr}Z[A_1',B_1'][A_2',B_2'],\\
 &\|[A^h,(B')^j]\|_{\rm HS}\le C_j h R^{h-1}.
 \end{split}
 \tag{EPO14}
\]
第一行可将 \(Z\) 乘在第一件上，与第二件交换时照常取出。再用实转置和循环，交错两项同值，另外两项也同值。第二行先用 \(A\) 两端的原隙。普通或磁的固定步原核 \(B_z'\) 有 \(\|((B')^j-I)B_z'\|_{\rm HS}\le C_{j,z}\)，因平方展开中同一普通主项 \(X\) 或磁主项 \(H_{2,n}\) 消掉。于是 \(\|[A,(B')^j]\|_{\rm HS}\le C_j\)，再沿 \(h\) 望远镜。此处用的是固定正**原**隙，未把两个不对易的传递交换成等号。

因此总计 \(n\) 排筛选、两段中各放若干排，两段间分别有固定正整数排原权时，四种背景中沿 NW11 的每一对相邻值的未归一迹差至多
\[
                            C J_s(1+n)^2 e^{n D_s}.
 \tag{EPO15}
\]
确实，先用 EPO14 收成一段，再按 EPO13 展开。\(A^2(B')^c,A^3(B')^c\) 对应的两对短圆按 NW11 各付 \(O(1)\)，余项按迹范数。若全是筛选排或只有一个原权空段，径用 EPO13。小于两排时直接作短圆比较。以此方法并没有单独上控各背景偏离 \(X\) 的量。

现在沿 \(x\) 将带静态磁 \(t\ell\) 的一步记作 \(S_{\rm pat}\)。在开口 \((S_{\rm pat})^{q/r}\) 中切换闭合 \(C_t\) 或 \(C_\ell\)。该核自伴正，与两个对合交换。令 \(E^-\) 为所改对合的奇投影。按原方向换轴，
\[
 \|(S_{\rm pat})^{q/r}(1-C)\|_1
      =2\operatorname{Tr}(S_{\rm pat})^{q/r}E^-
      \le C' J_q(1+n)^2 e^{nD_q}.
 \tag{EPO16}
\]
\(C_t\) 对应把 \(t\ell\) 改成 \(t(\ell+x)\)，\(C_\ell\) 对应改成 \(t\ell+x\ell\)。在这里把 EPO15 中的 \(g\) 按需取 \(\ell+x\)。余下 \(m\) 格包含两份时间记录的整个 \(x\) 投影，任意绝对值至多一的联合测试所插的核逐点受正总核支配，算子范数由 EPO8 付 \(C e^{vn D_1}\)。两次变换后沿 \(t\) 读，只余静态磁 \(x\ell\) 与电 \(C_\ell\)。删电及在第二份报告前后各加一次 \(C_\ell\)，沿 \(t\) 都用固定原权空段及 NW8，其他段只付 \(C e^{nD_1}\)。反走回去。若全是筛选排，所需的固定空隙改取在格界未读的袖段。将相邻固定个半格按原核支配，长段仍为空余的整步幂。用 \(\nu\) 记带 \(tg\) 闭合的筛后**未归一**联合律，则
\[
      \|\nu-C^{(2)}_*\nu\|_{\rm var}\le C J(1+n)^2 e^{nD}.
 \tag{EPO17}
\]
全筛版各次插入仍须不穿报告。报告的 \(x\) 截口放在开口，故 \(C_\ell\) 在报告上就是 \(C_g\)。筛选自身对这次翻动不变。没有在普通无缝圆上任意翻窗。

## 四　恢复原圆的一次变号系数

### 4.1　带拒绝的一步和多步

现在空间取一。令 \(G\) 为带通过条件的一步核值测度，可读 \(Y\)，\(G(1)=M\)。\(G^{[l]}\) 表顺序乘积及其 \(l\) 份报告。记 \(\alpha_{i,l}=\langle f_i,G^{[l]} f_i\rangle\)。有
\[
 \left(\sum_i\|\alpha_{i,l}-\theta_i^{\otimes l}\|_{\rm var}^2\right)^{1/2}
          \le C l e^{lD_1},\qquad
 \|\operatorname{offdiag}(V^*M^l V)\|_{\rm HS}
          \le C(1+l\sqrt{J_1}) e^{lD_1}.
 \tag{EPO18}
\]
第一行不带 \(K\)。一步比较以 NW18 读整格的报告和通过状态，投影到通过部分。多步在首份及后缀之间切出固定长原隙，把隙核换成 \(P_i^0=f_i\otimes f_i\)。两侧留下的通过因子在零到一间，先在隙核之差上逐点取绝对值，再对报告积分。短侧按 [IW10](../physical-interface190/README.md) 的单侧平方和收费。长侧留整步 \(M\) 幂，只有最靠前的不整步按原核收费。将切出的两段原袖长还给各自窗口，只须把相应的 \(\mathsf W_z f_i\) 换回 \(f_i\)，短步无权误差平方和有界。故每次换出一份 \(\theta_i\) 的二范数费用至多 \(C e^{lD_1}\)，已换前缀质量 \(\le1\)。第二行在一步用逐点 \(M\le B\) 和 IW9 的非对角估计，随后用 \(M^l-M=\sum_{u=0}^{l-2}M^u(M^2-M)\)。两式根据不同任务选用，第二式无需 \(M^l\) 在对角接近恒等。

### 4.2　只交换两段原权

前一份读 \(j+1\) 格，后一份读一格，\(j\ge0\)。两隙取原权格数 \((1,2),(2,1)\)，闭合放回程。后一种减前一种，记 \(H=G^{[j+1]},\,L=G,\ \Delta=B^2-B\)。未归一测度之差是
\[
 \begin{split}
 \Delta\nu &=\operatorname{Tr}(H\Delta L B C_g-H B L\Delta C_g),\\
 \|B-K_0\|_{\rm HS}+\|\Delta\|_{\rm HS}
         +\|\Delta-d K_0\Lambda K_0\|_1&\le C.
 \end{split}
 \tag{EPO19}
\]
\(\Lambda\) 是 SS25 原调平窗对数。第二行用固定步 SS25–26，窗内两个共同减法的差为 \(O(1/X)\)，迹范数误差有界。筛选只落在 \(H,L\)，未给 \(\Lambda\) 换零点。

把 \(B\) 换成 \(K_0\) 按两件 HS 支付，再把 \(\Delta\) 换为 \(dK_0\Lambda K_0\)。前步对两隙差核逐点取绝对值，不改 HS。后步先将迹类误差拆秩一，向量逐点取绝对值。两段只付算子范数，故任意联合测试的误差均为 \(O(e^{(j+2)D_1})\)。在列矩阵展开中去两条非对角。以 \(A_H=V^* M^{j+1}V,A_L=V^*MV,\ T_0=V^*\Lambda V\)，一项上端例如
\[
 \|\operatorname{offdiag} A_H\|_{\rm HS}
                \||T_0|\|_{\rm HS}\|A_L\|
       \le C(1+(j+1)\sqrt{J_1})e^{(j+2)D_1}.
 \tag{EPO20}
\]
逐点绝对值只加给 \(T_0\)，其余质量矩阵非负。\(C_g\) 在列上为置换。另一次对调两段，已保留的对角范数不超过原范数。剩余项为
\[
 d\sum_{gi\ne i}\langle f_i,\Lambda f_{gi}\rangle\,
                  \alpha_{i,j+1}\otimes(\alpha_{gi,1}-\alpha_{i,1}).
 \tag{EPO21}
\]
前隙增长时，前号 \(i\) 之后是 \(gi\)，故搭档项为正。用 SS27 在全号一范数上换成 \(a_i\)，再按 EPO18 及 \(\sum a_i^2\le C\) 换两条行，费用在 EPO20 量级。对第二份用 \((I-C_*)/2\)，对第一份的最后一格用 \(I-C_*\)，除以 \(-d\)。第二次翻动只是有界测度算子。由 EPO17，
\[
 \boxed{\quad
 \left\|\sum_i a_i \theta_i^{\otimes j}\otimes
                 (\theta_i-\theta_{gi})^{\otimes2}\right\|_{\rm var}
       \le C J(1+j)^2 e^{jD}.
 \quad}
 \tag{EPO22}
\]
固定的两格指数由 G3 吸收。取零权行时按次概率直接理解。

### 4.3　从有符号预算到存活权

在独立的统计实验中按 \(b_i/L_b\) 取 \(I\)，给号独立抽 \(k\) 次 \(\bar\sigma_i\)。\(H_j\) 为最先的 \(j\) 次，\(\widehat\sigma_j\) 为下一次的后验预测，\(R_j={\rm TV}(\widehat\sigma_j,C_*\widehat\sigma_j)\)。按 \(H_j\) 取预测与其中心像的最优事件，尾两份乘同一个事件指示。EPO22 逐号所得为非负平方，系数为 \(a_i s_i^{j+2}\)，\(j<k\) 时不低于 \(b_i\)。Jensen 给
\[
                  L_b E R_j^2\le C J(1+j)^2 e^{jD}.
 \tag{EPO23}
\]
用 [IW16–17](../physical-interface190/README.md) 检验归一行与其中心像的密度差符号。此函数在本号均值为 \(\bar d_i\)，在预测行上绝对均值至多 \(R_j\)。均值转成二元概率，KL 数据加工及熵链式给
\[
 H_b\ge\sum_{j<k} I(I;Y_{j+1}\mid H_j)
 \ge k\sum_i (b_i/L_b)\phi(\bar d_i)-
                   \sum_{j<k}\log(1+\sqrt{E R_j^2}).
 \tag{EPO24}
\]
故得 EPO5。也可按 IW17 将 \(\phi\) 改为各归一行的 JS 散度，并从先验预算扣除每次新增的轨道信息。这里的减权只在 EPO23 展成平方后使用。

因为 \(H_b\le S+O(1)\)，取 \(k\) 如 EPO6，保留 \(\bar d_i\ge\delta/2\)，将常数选到 \(H_b/k\le\phi(\delta/2)/2\)，得 EPO6 第一式。写 \(\sigma_i\) 为按通过与否的混合，立刻有
\[
 |\bar d_i-d_i|\le2(1-s_i),\qquad
 {\bf1}_{d_i\ge\delta}
 \le {\bf1}_{\bar d_i\ge\delta/2}s_i^{k+1}
       +{\bf1}_{d_i\ge\delta}\,(k+1+4/\delta)(1-s_i).
 \tag{EPO25}
\]
与 EPO10 和 Cauchy 合用给另两式。还可以只给通过率下端。对 \(0<\xi<\delta/4\)，
\[
 \sum_{d_i\ge\delta,\ 1-s_i\le\xi} a_i
        \le C_\delta J k^2
                  \exp[kD+(k+1)\log(1/(1-\xi))].
 \tag{EPO26}
\]
例如能取一筛法使 \(J=X^{o(1)},\,D_q=o(1)\)，且除 \(X^{o(1)}\) 权外全部越线号上 \(1-s_i=o(1)\) 一致成立，则 \(W=X^{o(1)}\)。这里不需 \(K=X^{o(1)}\)，也不需原矩形首指数小。

## 五　保留厚度，把前因子由二次降到一次

固定一份 \(\mathcal P\) 与其上的 \(F\)。以下有两种选择。

* \(\mathcal P\) 只用一张 \(t\) 切片或一张 \(x\) 切片。拒绝条件仍为 \(F\)。
* 在同一四分格内沿 \(x\) 放两份互隔固定正距的平移副本。只在**两份都发生** \(F\) 时拒绝该四分格。每份都允许正厚度。比如 \(N=4,m=1\) 时，四分格宽 \(1/8\)，可放两只原内室。时间上取 \(d\) 足够接近 \(1/8\)。照旧按整个四分格反射。\(K=1+XP(F)\) 只用一份。

上述筛选依然是前述通则的特例，EPO10 中单件坏事的费用只会减小。令 \(L=B-M\) 表被拒绝的未归一核，逐点非负。两种选择都有
\[
 0\le\operatorname{Tr} L B C_g\le C K,\qquad
 0\le\sum_i\langle f_i,L f_{gi}\rangle\le C K .
 \tag{EPO27}
\]
第一式对有限个拒绝事件取并。若在 \(t\) 切片上，直接以 \(t\) 为时间，按电闭合的奇偶，把单片非负乘子在带 \(C_g\) 的迹上放大到无缝迹。若在 \(x\) 切片或沿 \(x\) 分两处，按 NW11 在这只固定短圆把 \(tg\) 经 \(t\ell,t\ell+x\ell\) 改成 \(x\ell\)，只费 \(O(1)\)。现在以 \(x\) 为时间，余下是普通核加一次 \(C_\ell\)。一片用同一奇偶比较。两处则单个受限核的 HS 范数按 EPO9 至多 \(C\sqrt K\)，两件配对，其余两隙只付算子范数。最后由 \(\|B-K_0\|_{\rm HS}\le C,\ \|L\|_{\rm HS}\le C\sqrt K\) 换到第二式。没有把一次项当作概率零，也没有假设在给定号后两处独立。

**换隙步骤改用筛后幂。** 取 \(h\ge1\)，两隙格数 \((2,2+h),(2+h,2)\)。所有排都筛。令
\[
 D_h'=(M^{2+h}-M^2)/h,\qquad A'=M^3-M^2 .
\]
有
\[
 \begin{split}
 \|D_h'\|_{\rm HS}&\le C\sqrt K e^{hD_1},\qquad
 \|D_h'-K_0 A' K_0\|_1\le C K(1+h)e^{hD_1},\\
 \sum_{gi\ne i}\left|\langle f_i,A'f_{gi}\rangle-d a_i\right|
            &\le C K .
 \end{split}
 \tag{EPO28}
\]
第一项展开成 \(M^l(M^2-M)\) 的平均，\(1\le l\le h\)。第二项先用 EPO13，再以 \(A'=M(M^2-M)\) 用 \(\|(I-K_0)M\|_{\rm HS}\le C\) 和 EPO10，另一侧同理。末行先将 \(B^3-B^2\) 按 SS25、27 处理。再把 \(M=B-L\) 展开，含两件以上 \(L\) 时迹范数为 \(O(K)\)。含一件时，\(\langle f_i,B^a L B^b f_{gi}\rangle\) 的 \(B^a,B^b\) 可在**两列上**换成恒等，总误差 \(O(\sqrt K)\)，用 IW9 和 \(\|LV\|_{\rm HS}\le C\sqrt K\)。余下由 EPO27 付，线性项的合并系数是 \(-3+2=-1\)。若只有 \(\|L\|_{\rm HS}\) 的上端，末行不能这样写。

在 EPO19 中除以 \(h\)，把 \((B,\Delta,d\Lambda)\) 换为 \((M^2,D_h',A')\)。\(\|M^2-K_0\|_{\rm HS}\le C\sqrt K\)，\(\|A'\|_{\rm HS}\le C\sqrt K\)。EPO20 的两件 HS、EPO28 的迹范数和系数替换一共至多 \(C K(1+j+h)e^{(j+h)D_1}\)。EPO17 的费用为 \(C K(1+j+h)^2e^{(j+h)D}/h\)，固定格数的指数已并入常数。取 \(h=1+\lfloor\eta j\rfloor\)，任意固定 \(0<\eta\le1\)，于是 EPO22 右端可改成
\[
                         C_\eta K(1+j)e^{(1+\eta)jD}.
 \tag{EPO29}
\]
这也给 EPO5 的对应版本。按 EPO25 还原并取 \(\eta=1\)，
\[
 \boxed{\qquad W\le C_\delta K k\, e^{2kD},\qquad
              k=\lceil C_\delta S\rceil .\qquad}
 \tag{EPO30}
\]
对没有筛选的长圆，EPO29 只用 \(D=d(A_q+v A_1)\)，\(A_s=\log^+\|\mathsf W_1^{(s,1,1)}\|\)。可将 \(q\) 固定到实际开口以内的任意有理数，无 \(q<1/2\) 的要求。所用两根的比较在同一格成立。将 \(d\) 从上方逼近室宽、最后令 \(\eta\downarrow0\)，得 IW5 中以 \(A_q+v A_1\) 代替 \(A_*\) 的版本。对每次固定选择先过层极限。用筛选时 \(D\) 需按筛后的实际步计，不可用原来未筛的 \(A_s\) 作等号。

## 六　一次测量只需一个截面的正模

### 6.1　从最大根到可辨权

在 EPO30 的布局，下面只用空间 \(q,1,1\) 上的**普通原谱**。写 \(B_q\psi_l=e^{d\lambda_l}\psi_l\) 为实规范正交基的正根，完整计重数。\(0<\tau\le1\)，取
\[
 R_\tau=(B_q-e^{d\tau}I)_+,\qquad
 v_\tau(z)=\sqrt{\sum_{\lambda_l>\tau}(e^{d\lambda_l}-e^{d\tau})|\psi_l(z)|^2},
 \qquad \|v_\tau\|^2=\operatorname{Tr} R_\tau\le C/\tau .
 \tag{EPO31}
\]
正根高于 \(\tau\) 的个数至多 \(C/\tau^2\)，两界均由 G3 的加热平方和。\(v_\tau\) 是整个谱投影加权对角的平方根，基的选择不影响它。取两端各为 \(v_\tau\) 的一格**不筛**开段，按原核积分。在一个预定四分格中，将所用单份或两份 \(\mathcal P\) 各自反读到同一记录空间，取其边缘之和为 \(\nu_\tau\)。记录取点规与旁向中心商。总质量 \(\le C/\tau\)。取 \(P^{\mathcal P}\) 为单位普通圆在同一商上的概率。

对每个筛法，若 \(\Lambda=\|M_q\|>1\)，取相应单位本征列 \(u\)。由于 \(M_q\) 为正半定，\(\Lambda u\otimes u\preceq M_q\)。由逐点 \(M_q\le B_q\) 可以把 \(u\) 取为非负。因此
\[
 \begin{split}
 \Lambda&\le\langle u,B_q u\rangle
       \le e^{d\tau}+\langle u,R_\tau u\rangle
       \le e^{d\tau}+\Lambda^{-1}\operatorname{Tr}(R_\tau M_q),\\
 \operatorname{Tr}(R_\tau M_q)&\le
           \langle v_\tau,M_qv_\tau\rangle\le\nu_\tau(F^c),\qquad
 D\le\frac{d\tau+\nu_\tau(F^c)}q .
 \end{split}
 \tag{EPO32}
\]
核逐点有 \(|R_\tau(z,z')|\le v_\tau(z)v_\tau(z')\)。通过须在所选四分格至少有一份不拒绝，故最后一步只用并集。若 \(\Lambda\le1\)，直接用 EPO7。这样两份都坏才拒绝，既能让 EPO27 成立，又只需两份各自的高模边缘，不求两份高模独立。

给 \(L>0\)，在共同底下按密度定义
\[
 \omega_\tau(L)
 =\int \min\{d\nu_\tau,\ X\,dP^{\mathcal P}/L\}
 =\min_F\{\nu_\tau(F^c)+XP^{\mathcal P}(F)/L\}.
 \tag{EPO33}
\]
选 \(d\nu_\tau>X\,dP^{\mathcal P}/L\) 为 \(F\)，平局可任意。\(K\le1+L\omega_\tau(L)\)。于是得到一个不含未知 \(A\) 的上端，
\[
 \boxed{\qquad
 W\le C_\delta S\,[1+L\,\omega_\tau(L)]\,
               \exp\{C_\delta S(\tau+\omega_\tau(L))\}.
 \qquad}
 \tag{EPO34}
\]
常数与 \(\tau,L\) 无关。若用一般单件厚探针且只放一份，可改用 EPO6，前面的 \(S\) 换为 \(S^2\)。两处布局可自行选择。EPO34 用到固定正紧形状的 G3 常数，允许原最高指数有正下端。

例如在每个固定 \(\tau>0\) 下可以用 \(XP^{\mathcal P}(F)=X^{o(1)}\) 的事件覆盖 \(\nu_\tau\) 到 \(o(1)\) 漏量，则 \(W=X^{o(1)}\)。先固定 \(\tau\) 后再使它趋零。若 \(\tau=1/S\)，存在一件事使 \(XP^{\mathcal P}(F)=O(1)\)、漏量 \(O(1/S)\)，则 \(W=O_\delta(S)\)。这两个条件涉及开段上的实际局部占用，不只看正指数个数。

### 6.2　反过来逐号核查

将 EPO34 外常数记为 \(C_0\)，指数内常数记为 \(C_1\)。若 \(H=\log(W/(C_0 S))\to\infty\)，固定 \(0<\alpha<1\)。取 \(c_\alpha>0\) 使 \(2C_1c_\alpha<(1-\alpha)/2,\ c_\alpha<1\)。则充分晚时
\[
 \tau=c_\alpha H/S,\qquad L=(S/H)e^{\alpha H}
       \quad\Longrightarrow\quad
             \omega_\tau(L)> c_\alpha H/S .
 \tag{EPO35}
\]
否则 \(e^H\le(1+c_\alpha e^{\alpha H})e^{2C_1c_\alpha H}\)，矛盾。若 \(\log W\ge\theta\log X\)，对任一 \(0<p<\theta\)，取 \(\alpha\theta>p\)，再固定小 \(\tau_0>0\)。因 \(v_\tau\) 随 \(\tau\) 下降而逐点增加，可得
\[
                    \omega_{\tau_0}(X^p)\ge c_{\theta,p,\delta}>0 .
 \tag{EPO36}
\]
这里 \(p\) 为严格小于 \(\theta\) 的固定幂，未声称临界等号。原 \(A_q\) 至少 \(\tau_0\) 只是一个较弱的必要条件。

更具体地，对一根高模用 \(|\psi_l|\) 放在开段两端，取一处报告的边缘为 \(\eta_l\)，其总质量介于 \(e^{d\lambda_l}\) 和 \(e^{dA_q}\) 之间。可以在 EPO32 直接逐根上控 \(\operatorname{Tr}(R_\tau M_q)\)，在 EPO33–36 全程使用
\[
       \nu'_\tau=\sum_{\lambda_l>\tau}(e^{d\lambda_l}-e^{d\tau})
                       \sum_{\rm 位置}\eta_l .
 \tag{EPO37}
\]
这需要从头对 \(\nu'_\tau\) 选拒绝事件。此时用 \(\min(\sum a_j,b)\le\sum\min(a_j,b)\)，固定 \(\tau_0\) 时仅有常数个加项。故有一根 \(\lambda_l>\tau_0\) 和一处位置，在相同报告空间上有一份次测度 \(\zeta\)，可使
\[
 \begin{split}
 \|\zeta\|_{\rm var}&\ge c'_{\theta,p,\delta},\qquad
       0\le\zeta\le\eta_l/\eta_l(1),\\
 \zeta&=\sum_i\zeta_i,\qquad
       0\le\zeta_i\le C X^{-p} P_i^{\mathcal P}.
 \end{split}
 \tag{EPO38}
\]
取归一行与 \(X^{1-p}P^{\mathcal P}\) 的重叠，按原普通后验拆成各 \(i\)，用 NT4 的最大先验，略去常数个坏号只改 \(O(X^{-p})\)。正权重有固定上端，所以将一项换成归一行至多损失固定倍。任删 \(o(X^p)\) 个号后仍有正质量。这是在**同一份局部原记录商**上的重叠，未要求这些号都属于 \(S_\delta\)，也没有把 \(|\psi_l|\) 当成原本征方向。即使高模是单重，也可能广泛分散。

## 七　把同一筛法用于 ESP 的整根长柱

这里给第二种用法。无需把 \(W\) 与 \(S\) 的量级预先关联。\(U=\log W\to\infty\)，\(\pi_i=a_i{\bf1}_{d_i\ge\delta}/W,\ \Sigma=\sum_i\pi_i P_i\)。\(Z_i=\log[k_D(V\mid A)/q_{i,D}(V)]\) 为 [ESP3](../physical-spine195/README.md) 的真原圆读数。此节 \(D\) 在 \(Z_i\) 内指两条长墙。短端 \(A\)、中截面 \(V\) 读全部切向边，角边给长墙，时间键保留。预测读两条长墙，可预先按号选，零预测处取 \(+\infty\)。只在辅助柱上筛。

取 \(d=1\)，\(N\) 为充分大的固定偶数，\(r=1/N\) 小于内室和两侧公开段之间预留的每道 \(x\) 隙的十分之一。在各单位段中间留一只长 \(<1/8\) 的共同短窗，能够装入 \(Y\) 或该段全部三片带。筛选放在窗外的四分格内，离短窗和格界均有固定正距。选 \(x_\pm\) 在格界，留 SP6 的公开段与十六框，其余放法照 ESP18–30。必要时缩小固定的 \(d_0,h_0\)。此节 \(q=1-mr\) 只需选到 \(m\) 格足以覆盖 \([x_-,x_+]\)。由 EPO7，
\[
          D_s\le (s/r)D_r\quad (s/r\text{ 为正整数}).
 \tag{EPO39}
\]
以下只用一个最窄普通截面。给足够小的固定 \(\kappa>0\)，若 \(K\le e^{\kappa U}\)，取偶数 \(R\) 使
\[
 R\asymp \min\{e^{\kappa U},\kappa U/D_r\},\qquad
 R\le\min\{e^{\kappa U},\kappa U/D_r\},\qquad U/0=+\infty .
 \tag{EPO40}
\]
例如向下取最近偶数。仍有 \(R\gtrsim U\)。则对原圆的 \(H_0U^{-1/3}\le h\le h_0\)、半长 \(0<d_{\rm box}\le d_0\) 与 \(1\le b\le\min(R,\lfloor U\rfloor)\)，
\[
 \boxed{\begin{split}
 q_{i,D}=q_D:\quad&\Sigma\{Z_i<c_\delta R U\}\le C e^{-cU},\\
 \text{按号预选}:\quad&\Sigma\{Z_i<c_\delta R U/b\}
        \le C(d_{\rm box}+h)(h/R)^{1/4}e^{-c b}.
 \end{split}}
 \tag{EPO41}
\]
门槛记为 \(t\)，左端均可换成 \(E_\Sigma(1-Z_i/t)_+\)。与 ESP5 相比，指数读 \(D_r\)。在 EPO31–33 取空间宽 \(r\)、只测一份，若某个 \(\tau\downarrow0\) 有 \(\omega_\tau(e^{\kappa U/2})\to0\)，则可得 \(R/U\to\infty\)。确实用 EPO33 选 \(F\)，有 \(K\le1+e^{\kappa U/2}\omega_\tau,\ D_r\le\tau+\omega_\tau\)。原来所有 \(A_s\) 都只需紧形状上界。

### 7.1　镜移无需连续平移群

写 \(w=3R+2,\ a=w+1,\ T'=48a\)。以筛后的单位步 \(M_1\) 及两端原列 \(f_i\) 构造长 \(w\) 开柱，核值测度 \(G_*\)，
\[
 n_i=\langle f_i,M_1^w f_i\rangle,\qquad Q_i=\langle f_i,G_* f_i\rangle/n_i,
 \qquad \mathfrak B=C(1+K)^C(1+w)^C e^{CwD_r}.
 \tag{EPO42}
\]
\(\mathfrak B\) 允许固定次幂。由 EPO10 和 \(\operatorname{Tr} B_1^2=X+O(1)\)，有正质量通过。两端原袖给严格正核，\(n_i>0\)。在周长 \(T'\) 上，沿 \(x\) 读一格 \(S_{T'}\)。取 \(\mathcal U\) 为切向时间平移 \(\pm T'/l\)，\(l=12,24\)。它与核对易，且
\[
 \operatorname{Tr} S_{T'}=\operatorname{Tr} M_r^{T'},\qquad
 \operatorname{Tr}(S_{T'}\mathcal U)
     =\operatorname{Tr}(M_{lr}^{T'/l}\mathcal V_{\pm r}).
 \tag{EPO43}
\]
右侧 \(\mathcal V_{\pm r}\) 是该窄空间周上的一格 \(x\) 移位，符号取相应闭合约定。周期 \((T',0),(\pm T'/l,r)\) 可换成 \((T'/l,\pm r),(0,lr)\)，行列式绝对值一。两根新周期都整格，故筛选也完全匹配。这里没有假定任一格内的微小移位不变。

在 \(s=r,lr\) 和 \(j=2,3\)，有
\(\operatorname{Tr} M_s^j=X+O(K)\)，因短时拒绝事件按 EPO9 付 \(O(K)\)。插入 \(\mathcal V\) 也有同一上端和下端。事实上 \(B_s^j-M_s^j\) 逐点非负，HS 范数 \(\le C\sqrt K\)。展开成单个 \(B_s-M_s\) 与其他因子的乘积，在 \(j=2\) 时直接将另一件换成 \(B_s\)，误差按两件 HS 付 \(O(K)\)，余项插入 \(\mathcal V-I\) 由 \(\|B_s(\mathcal V-I)\|_{\rm HS}\le C\) 支付。\(j=3\) 相同。无筛选插入由 G3 和 [XD8](../physical-diagonal176/CUTS.md) 的非零动量上端。用 EPO13、39，EPO43 两迹皆为 \(X+O(\mathfrak B)\)。取非平凡 \(l\) 次单位根 \(\xi\)，有 \(|1-\xi|\le (1-\Re\xi)/\sin(\pi/l)\)，因此
\[
 \|S_{T'}(1-\mathcal U)\|_1\le\mathfrak B,\qquad
           \|M_1^2(1-\mathcal V_{1/2})\|_1\le C K .
 \tag{EPO44}
\]
末式同理用半移。其余长弧若在 \(x\) 方向用 EPO8，若在 \(t\) 方向则直接用 \(M_1\) 的范数。由此两道留隙间的整条带可作上述真实平移，未归一变差质量改动至多 \(\mathfrak B\)，已有另一缝时保留酉乘法。

这里只需要分开内室所在窄弧和 \(S,B\) 所在的绕回弧。用 ESP11 的两种摆法，中心 \(8a+s,8a,-8a-s',-8a\)，\(s,s'=0,2a\)。先把两份窄弧整体沿 \(t\) 移 \(4a\)。此时四段的包络之间至少留 \(2a-w\)，将镜窄弧沿 \(x\) 暂移半周进入绕回弧，独移原窄弧消去 \(s\)，再将镜窄弧移回。互换原镜地位消去 \(s'\)，最后同移 \(-4a\)。各项均在 EPO44 菜单内。把绕回弧外包到含窄弧的半周像，不改两道留隙。\(w\) 偶使半柱起讫和镜面落在格界。反射拼接的筛选权完全相同。

### 7.2　核投影和回到原作用

令 \(D',E'\) 表上述两弧的任意报告。记 \(Q_i^*\) 为长柱上 \(D_*\) 大周界的行，\(H_j\) 为不同短窗内的整份数据，\(H_j^0\) 为原单位圆标准位置。得到
\[
 \begin{split}
 \sup_{|f|\le1}\sum_i
    |(Q_i^{D',E'}-Q_i^{D'}\otimes Q_i^{E'})f|^2&\le\mathfrak B,\\
 \sum_i\|Q_i^{H_1,\dots,H_j}-
              \textstyle\bigotimes_{l\le j}P_i^{H_l^0}\|_{\rm var}^2
           &\le\mathfrak B,\qquad j\le3R,\\
 \left\|\sum_i a_i(Q_i^*-Q_{gi}^*)^{\otimes2}\right\|_{\rm var}
           &\le\mathfrak B .
 \end{split}
 \tag{EPO45}
\]
核算如下。

1. 由 EPO10、IW9 望远镜，\(\|(M_1^p-I)V\|_{\rm HS}\le C p\sqrt K\,e^{pD_1}\) 对整数 \(p\ge1\) 成立，给出 \(\sum_i(n_i-1)^2\le\mathfrak B\)。反射平方在 EPO44 后同 ESP11，先对共同 \(f\) 的核差取 HS 平方，再用 \(V\) 投影。分开的摆法中间有 \(2a-w=w+2\) 个未读步，换一整步为 \(P_i^0\)，余步作用到端列后删去。单侧费用由
\[
 \|\,|M_1-P_i^0|f_i\|
 \le\|\,|B_1-P_i^0|f_i\|+\|(B_1-M_1)f_i\|
\]
和 IW10、EPO10 给出平方和 \(O(K)\)。换入 \(M_1^p f_i\) 时用第一句，及 \(|M_1-P_i^0|\le B_1+P_i^0\) 逐点。所有换位都先对误差核或向量取逐点绝对值，再对报告积分。归一的误差为 \(|n_i-1|\)，两份时再乘 \(1+n_i\)。这保留同一个 \(f\)，未对各号取不同上确界。
2. 分开各单位窗时，在相邻单位的格界切出固定宽原隙。按 EPO18 证明先换出最左窗，两端袖段只付固定原核，余下整段付 \(e^{pD_1}\)。一步原窗行可先把该单位全部筛选去掉，误差在列 \(f_i\) 的二范数和按 EPO10 支付。再删两端未读段，换短窗到 \(P_i\) 用 [FP11 后的比较](../physical-polar189/README.md)。每次换出的是真概率。这里没有用长一的整格可塞入原短弧。
3. 两个长 \(w\) 报告各作为一份，夹原权一、二步作 EPO19 的差。EPO14–17 允许这两个长幂。两段非对角质量按 EPO18 第二项，改系数用 SS27。保留整份 \(D_*\) 至取奇投影后才按第一项的归一误差换回 \(Q_i^*\)，不先拆小格。这给末式。

EPO45 第一项照 [ESP14–17](../physical-spine195/README.md) 先将各号大密度事件按两边缘裁切，再取共同并集。第二、三项替代 ESP18。**要改的内核**是给长周界 \(D_*\) 后的联合室核，须把其中的筛选因子一起积分、重新归一。因每件事在格内，竖墙取在格界，\(D_*\) 的两条横墙亦取在格界，给足后内核不读号。ESP26 封的两个内框的横片都在未筛的短窗，亦无筛选因子横穿。各 \(Y_j\) 在窗中央，实得密度有正底。ESP28 的十六只小矩形整座都在未筛窗中，分隔时保留中片公开台阶和时间键。各自四壁给足后核就是原来的 \(k_D\)。这一步保证 EPO41 的分子没有改动。

为标明误差与量词，取 \(s_0=\delta U/2^{16}\)，\(L_0=e^{U-s_0}\)，按 \(b\) 室一组共 \(l=\lfloor R/b\rfloor\) 组。在大周界的两份内核上试 \(\int\min(k_j,k_j')\)，共同阈值平方和按 EPO45 末式。低段 Cauchy 费用 \(\le C\sqrt{L_0\mathfrak B/W}\)。高段照 ESP20–24 取成功组数 \(N_*\)，以真组核和组边缘的等权混合相乘作归一试验。ESP25 只用第一式的大密度上端。横片分解、候选小框回原位均先用第二式，再在各短窗用 [NT7](../physical-transfer188/README.md)、[NC36–39](../physical-corridor189/README.md)。因此除指数小的误差外，ESP29–31 仍给
\[
 \sum_{j=1}^{16} Z_{i,j}\ge
                 N_*(U-s_0)-l\log2-10s_0-3,\qquad
          t_b=\delta R U/(512b).
 \tag{EPO46}
\]
前述 \(\mathfrak B\) 连同 \((1+R)^4\operatorname{poly}(U)\) 的候选比较数只取固定次。先取 \(\kappa\) 小到其合并对数小于 \(s_0/64\) 及 NC 的固定指数余量，再取 \(H_0\) 充分大付 \(e^{C/h^3}\)。共同预测取 \(b=1\)，在大内核中限制十六处全失败事件，仍是共同检验。ESP33–34 的配对平方给全失败概率 \(O(e^{-cU})\)，用短窗积比较开十六次根。按号时用 ESP22 的 \(N_*\ge\delta l/2\) 正概率及补概率 \(O(e^{-c b})+O(e^{-cU})\)，每侧 \(\asymp R/h\) 条带、每处 \(\asymp1/(d_{\rm box}+h)\) 个候选。回到积律后按 ESP37–40 数每侧至少两条失败带的事件，给 EPO41。ESP41 积负尾适用。这里把 [ESP19–41](../physical-spine195/README.md) 作为已有有限概率引理使用，不在给了筛后大周界的条件下假定组独立。

## 八　保留符号的有限矩阵与反向检验

### 8.1　不对本征列取逐点绝对值

EPO32 为了得到两份局部记录的概率比较，对高模列取了绝对值。若直接在同一普通短圆上检验，可以保留符号。写 \(M_q=H_F^*H_F\)，\(H_F\) 是含筛选的半步，沿时间从端片读往中央。定义
\[
 \begin{split}
 G_{\tau,F}
 &=\Big(\sqrt{c_l c_{l'}}\,
          \langle H_F\psi_l,H_F\psi_{l'}\rangle\Big)_{l,l':\,\lambda>\tau},
       \qquad c_l=e^{d\lambda_l}-e^{d\tau},\\
 \Omega_\tau(L)
 &=\inf_F\{\|G_{\tau,F}\|+XP^{\mathcal P}(F)/L\},\qquad
          0\le\Omega_\tau(L)\le\omega_\tau(L)\quad(\tau>0).
 \end{split}
 \tag{EPO47}
\]
这里 \(F\) 用 EPO30 的两类几何，或在第七节取相应的单件几何。\(G_{\tau,F}\) 的范数恰为 \(\|H_F R_\tau H_F^*\|\)。当 \(\Lambda>1\)，对 EPO32 中的 \(u\) 有
\[
 \Lambda(\Lambda-e^{d\tau})\le
       \Lambda\langle u,R_\tau u\rangle
   =\langle H_Fu/\sqrt\Lambda,\ H_F R_\tau H_F^* H_Fu/\sqrt\Lambda\rangle
   \le \|G_{\tau,F}\|.
 \tag{EPO48}
\]
中间等号用 \(H_F^*H_F u=\Lambda u\)。故 EPO34、35、36 还可以用更小的 \(\Omega_\tau\)，按逼近下确界取 \(F\)，不要求达到。EPO40–41 同样只要在 \(q=r\) 用相应的短矩阵。即使 \(\tau=0\)，固定格上这张表仍有限，截到任意 \(\tau>0\) 时
\[
  0\le \|G_{0,F}\|-\|G_{\tau,F}\|
      \le (e^{d\tau}-1)\|M_q\|\le C\tau .
 \tag{EPO49}
\]
这一项误差与根数无关。这里仍须共同 Gram。把矩阵范数换成各对角元的最大值会漏掉方向相加。由于 \(H_F\) 是真实半段积分，符号在同一次积分中相消，未将带符号谱投影当成逐点正核。EPO38 的单根正测度结论仍按 EPO37 证明。

另一项反查允许 \(K\) 很大。若 \(\log W\ge\theta\log X\)，一批权 \(\ge c W\) 的越线号上 \(1-s_i=o(1)\) 一致成立，而且 \(\|G_{0,F}\|=o(1)\)，则
\[
       1+\operatorname{Tr}[(M_q^2-M_q)^2]+
                \sum_i s_i^2(1-s_i)^2\ \ge W^{1-o(1)} .
 \tag{EPO50}
\]
由 EPO48 给 \(D_q=o(1)\)，EPO26 的两项指数代价为 \(o(\log W)\)，再用 EPO11。这允许许多未激活的原号被完全拒掉。若一项概率很大的筛选只把原号整批分开，还须在另一宽度的普通迹二差看到相应代价。

### 8.2　两类缺口不能略去

**稀少的根也可以在每个号上摊开。** 在 \(n\) 点常权空间上令 \(p=n^{-1/2}{\bf1}\)，\(B=I+\alpha pp^*\)，\(0<\alpha\le1\)。有正时间半群 \(B^t=I+[(1+\alpha)^t-1]pp^*\)，唯一严格正的对数根为 \(\log(1+\alpha)\)。固定正时迹为 \(n+O(1)\)，非零对数根的平方热和有界。单片原律均匀，最高模的平方律也均匀。若在中央片只留 \(n-j\) 点，用 \(P\) 记对角保留投影，则
\[
        \|B^{1/2}P B^{1/2}\|
            =1+\alpha(1-j/n)\quad(0\le j<n).
 \tag{EPO51}
\]
这是 \(PBP\) 在保留子空间的上根。任何 \(j=o(n)\) 的单片剔除都不能降低极限指数。固定小于 \(\log(1+\alpha)\) 的阈值下，EPO33 型的 \(\omega_\tau(n^p)\) 对 \(0<p<1\) 不趋零。逐号占用 \(1/n\) 小，按号相加的占用仍为一。

若可读短段两端，反而能用单条规则消掉增长。将一段长 \(b>0\) 中两端不同的路径拒掉，记 \(c_b=(1+\alpha)^b-1\)。被拒的单步核为 \(c_b(pp^*-I/n)\)，在周长 \(2b\) 的普通未归一费用和剩余核为
\[
 \operatorname{Tr}\{c_b(pp^*-I/n) B^b\}
             =c_b^2(1-1/n),\qquad M=(1+c_b/n)I .
 \tag{EPO52}
\]
这条读法直接测一个变化。这里只验单向正传递中的筛选效果，未称它能在 Wilson 场上按同样几何读出所有号。作为相反的单根表，可取 \(B=I+\alpha e_1 e_1^*\)，只去第一点便使上根降到一，原费用仍为常数。两张表的正时间迹完全相同。

**为什么不能无条件把两次拒绝简化成一次。** 在 \(n\) 对互换点上，每对取正矩阵
\(B=I+\epsilon C\)，\(C\) 为两点互换，\(\epsilon=n^{-1/2},\ n\ge2\)。让拒绝核 \(L=\epsilon C\) 在每对只留变动。则
\[
 \operatorname{Tr} LB=2,\quad
 \|L\|_{\rm HS}^2=2,\quad
 \operatorname{Tr} L B C=2\sqrt n .
 \tag{EPO53}
\]
所以 EPO28 的线性项不能由通常的拒绝概率和 HS 界支付。这个例子的单缝时间一次矩没有四轴约束。在 [SS38](../physical-sheet186/EXAMPLE.md) 的带固定点表中也可取自由块的一次变化，普通两次才回到起点，费用有界。闭合翻转只需一次，费用为平方根阶。EPO27 用了实际开口和再换轴。EPO19 的原权交换没有这一线性难点。

## 九　直接按原号的命中率付任意固定次方

这一节给一个更小的实际费用。时间片版本在 EPO31 的原谱上直接用 \(\psi_l^2\)，无需两头放 \(|\psi_l|\)。这里的 \(h\ge2\) 是固定整数，与第七节的带宽无关。

### 9.1　先把短时费用换成原号的矩

在同一四分格里取 \(h\) 份 \(\mathcal P\) 的**时间平移**，各隔固定正距，沿 \(x\) 的位置相同。每个四分格只在 \(h\) 份全命中 \(F\) 时拒绝。镜像及整格复制照旧。写 \(p_i=P_i^{\mathcal P}(F)\)，在普通原位置选择其中一份。则在 EPO29、30 可将 \(K\) 换成
\[
               K_h=1+\sum_i p_i^h .
 \tag{EPO54}
\]
常数随固定菜单变化。若一份有正时间厚度，须能照上面安放。若只用一张时间片，可以取**任意**预定的 \(h\)。在先固定 \(h\) 的极限里，所有这些选择可保持 \(d,q,N\) 不变。

证明用到**未归一**的单次命中核 \(H\)，在普通空间一上，含两端固定原袖段，不带别次探针。和 EPO11 同理，
\[
 H=V\operatorname{diag}(p_i)V^*+O_{\rm HS}(1),\qquad
       \|H\|_{\mathfrak S_h}\le C_h K_h^{1/h}.
 \tag{EPO55}
\]
前式不用 \(H\) 自伴。左、右分别靠原袖换到 \(K_0\)，以 \(V^*HV\) 的非对角受原短步支配，NW18 处理对角。后式中 \(\mathfrak S_h\) 为奇异值的 \(\ell^h\) 范数。可取每份袖段全同，空间移位、空间反射为酉共轭，时间反射为取伴随，都保持此范数。

在普通单位圆把 \(h\) 份全中写成以上 \(h\) 个核和余隙的循环迹。用迹的 Hölder 不等式，每份核按 EPO55，余隙只付算子范数。同样在 EPO27 的长 \(2d\) 短圆，末端多一个酉 \(C_g\) 不影响此估计。因此，记 \(\mathfrak F\) 为一个四分格中全命中，
\[
      XP(\mathfrak F)+\operatorname{Tr}[(B-M)B C_g]\le C_h K_h .
 \tag{EPO56}
\]
第二项先按 \(4N\) 个四分格取并。EPO9–10 对**整件** \(\mathfrak F\) 用第一次比较，EPO27 用第二次，其余证明不变。此处没有将同号的各次命中当成独立。尤其 \(p_i\) 很小时，这比只收一次命中率有利。

### 9.2　单片的有符号传播

现在 \(\mathcal P\) 在一张 \(t\) 片中，取同一记录商。记
\[
 \rho_\tau=\sum_{\lambda_l>\tau}c_l\rho_l,\qquad
    \rho_l=(\mathcal P)_*(|\psi_l|^2\,dz),\qquad
    c_l=e^{d\lambda_l}-e^{d\tau}.
 \tag{EPO57}
\]
\(dz\) 为普通单片底。这里是空间 \(q\) 的原谱。\(B_q\) 与平移、反射交换，故**加权和** \(\rho_\tau\) 在各横向位置反读后相同。无需每根在平移下各自不变。

沿时间从一端走到中央，半步为 \(H_F\)。左、右镜份合计 \(b=2q/r\) 个横向位置。对其子集 \(A\) 令 \(Q_A\) 是这 \(A\) 处皆命中的单片指示乘子，\(H_A\) 是只在预定的 \(h\) 个时刻各插 \(Q_A\) 的普通半步。按发生全中拒绝的位置作容斥，
\[
 \begin{split}
 H_F&=\sum_{A\subseteq[b]}(-1)^{|A|}H_A
       =\sum_A(-1)^{|A|}(H_A-H_\varnothing),\\
 \|(H_A-H_\varnothing)\psi_l\|&\le
       C h\,\|(1-Q_A)\psi_l\|,\qquad
 \|(1-Q_A)\psi_l\|^2\le\sum_{a\in A}\int_{F_a^c}|\psi_l|^2\,dz .
 \end{split}
 \tag{EPO58}
\]
沿时间望远镜，差因子以前的传播都用原权，作用到 \(\psi_l\) 后只乘原指数。后面的投影范数至多一，全部原段长度之和不超过 \(d/2\)。\(F_a\) 表相应位置的读法。容斥只在固定个横向位置上用，**时间上没有 \(2^h\) 项**。由此
\[
 \operatorname{Tr}(R_\tau M_q)=\sum_l c_l\|H_F\psi_l\|^2
       \le C_N h^2\rho_\tau(F^c),\qquad
 D\le\frac{d\tau+C_N h^2\rho_\tau(F^c)}q .
 \tag{EPO59}
\]
和式限于 \(\lambda_l>\tau\)。绝对值是在减掉不加乘子的半步以后才取的。若先用 \(|\psi_l|\) 作端列，没有 \(W_v\psi_l=e^{v\lambda_l}\psi_l\) 的等式。

由 EPO30、54、59 可以直接使用一件指定事件，不必先求最优筛法，
\[
 \boxed{\quad W\le C_{\delta,h} S
         \left(1+\sum_i P_i^{\mathcal P}(F)^h\right)
       \exp\left\{\frac{C_\delta S}{q}
          \left(d\tau+C_N h^2\rho_\tau(F^c)\right)\right\} .\quad}
\]
例如全部正常号上命中率都为 \(X^{-1/4}\) 时，一次命中需按 \(X^{3/4}\) 计，四次全中的前因子为 \(O_\delta(S)\)。此例只说明矩费用，指数项仍须查 \(\rho_\tau(F^c)\)。

### 9.3　正模的平方律必须与多少原号重叠

写 \(P_i'=P_i^{\mathcal P}\)。在同一个原记录商上取
\[
 \begin{split}
 \omega_{\tau,h}(L)
   &=\min_{0\le f\le1}\left\{\rho_\tau(1-f)
                     +L^{-1}\textstyle\sum_i(P_i'f)^h\right\},\\
 W&\le C_{\delta,h}S(1+L\,\omega_{\tau,h}(L))\,
       \exp\{C_\delta S[d\tau+C_N h^2\omega_{\tau,h}(L)]/q\}.
 \end{split}
 \tag{EPO60}
\]
直接将 \(F=\{f\ge1/2\}\) 用在 EPO54、59，损失 \(2^h\) 只在前因子，漏量至多加倍，已并入常数。\(k=\lceil C_\delta S\rceil\) 的熵余量可以与 \(h\) 无关。若改为正厚度探针，用 EPO31–32 同一开段上 \(h\) 处边缘之和代替 \(\rho_\tau\)，同样成立。那里不必用 \(h^2\) 乘漏量。

**一个不含任何首指数小量的判据。** 对每个固定 \(\tau>0\)，若在同一固定几何有事件 \(F\) 覆盖 \(\rho_\tau\) 到 \(o(1)\) 漏量，且除 \(X^{o(1)}\) 个原号外 \(p_i\le X^{-\beta_\tau}\)，其中 \(\beta_\tau>0\) 可任意小而固定，则 \(W=X^{o(1)}\)。取固定 \(h>1/\beta_\tau\)，由 EPO54、59 及 EPO30，先过层再让 \(\tau\downarrow0\)。即使 \(XP(F)\) 是很大的正幂也可用。若在 \(\tau=1/S\) 有同样的覆盖到 \(O(1/S)\) 漏量及某一固定 \(h\) 的 \(K_h=O(1)\)，则 \(W=O_\delta(S)\)。

反向检验还有逐号形式。取极小函数 \(f_*\)，记 \(u_i=P_i'f_*\)。在底 \(\rho_\tau+\sum P_i'\) 的 \(L^2\) 中，区间 \(0\le f\le1\) 弱紧，目标只用有限个连续线性积分，故极小存在。一阶变分使 \(f_*\) 最小化同一区间上的线性目标 \(\rho_\tau(1-f)+\sum_i b_i P_i'f\)。于是
\[
 \begin{split}
  b_i&=(h/L)u_i^{h-1},\quad
  \int\min\{d\rho_\tau,\textstyle\sum_i b_i\,dP_i'\}
         =\omega_{\tau,h}(L)+(h-1)L^{-1}\sum_i u_i^h ,\\
  \max b_i&\le h/L,\qquad
       \sum_i b_i^{h/(h-1)}
          \le h^{h/(h-1)} L^{-1/(h-1)}\omega_{\tau,h}(L).
 \end{split}
 \tag{EPO61}
\]
这是原号实际命中率的一次联合检验，不必先把各号混成平均行。

若 \(\log W\ge\theta\log X\)，固定 \(0<p<\theta\)。取 \(\tau_0>0\) 小到 EPO60 中 \(C_\delta d\tau_0/q<(\theta-p)/4\)，与 \(h\) 无关。令 \(L=X^p\)。对每个固定 \(h\ge2\)，充分晚时 \(\omega_{\tau_0,h}(L)\ge c_h>0\)，否则 EPO60 不足以支付 \(X^\theta\)。由 EPO61 的重叠次测度，先按 \(\sum_l c_l\rho_l\) 拆到某根，再按 \(\sum_i b_iP_i'\) 的后验拆到各号。只有固定个高模，加权系数有上端。故有一根 \(\lambda_l>\tau_0\)，在该片上
\[
 \boxed{\begin{split}
  \zeta=\sum_i\zeta_i&\le\rho_l,\qquad \zeta(1)\ge c'_h>0,\qquad
    0\le\zeta_i\le w_i P_i',\\
  \max_i w_i&\le C_h X^{-p},\qquad
   \|(w_i)\|_{\ell^{h/(h-1)}}\le C_h X^{-p/h},\\
  \zeta(E)&\le C_h X^{-p/h}\left(\sum_i P_i'(E)^h\right)^{1/h}
              \quad\text{对每个事件 } E .
 \end{split}}
 \tag{EPO62}
\]
常数还可依赖 \(\delta,\theta,p\) 和固定几何。与直接把 \(X^{1-p}P^{\mathcal P}\) 拆开相比，末两行约束**同一批**行的合计贡献。任删 \(o(X^p)\) 个号仍有正质量。对于覆盖这根平方律到 \(o(1)\) 的事件，在其余号上命中率的 \(h\) 次方和必须至少为 \(c''_h X^p\)。根和保留的次测度可随 \(h\) 而变。不能据此断言存在固定比例的越线号，或将 \(h\) 直接取到随层增长。

**一次厚探针也有平方费用。** 若几何只能装下一件厚 \(F\)，在 EPO6 仍可将末式的 \(K\) 换为 \(K_2\)。确实 EPO55 给单次命中核在空间一的 HS 平方 \(\le C K_2\)。该 HS 平方就是两次镜像命中的普通圆质量。把该**共同事件**沿 \(x\) 用 EPO9 移到宽 \(q\)，仍至多 \(C K_2\)，两份共用同一 \(x\) 支撑。单次命中核在这里取整步 \(d\)，以两端原隙补齐。逐点 \(B_s-M_s\) 受 \(4s/r\) 份这种核之和支配。故两种宽度均有 \(\|B_s-M_s\|_{\rm HS}^2\le C K_2\)，由此控制 \(J\)。在原圆，各镜份的单次命中率平方和也由 EPO55 反向给出，或直接由 NW18 和 \(\|V\|\le C\) 作用于相应核得到。再用有限并、EPO25 与 Cauchy。这里保留 \(S^2\) 前因子，未将一次厚命中误作 EPO27 的两处。

### 9.4　原号的矩也可以不分号地复核

在普通单位圆上读同一四分格内 \(h\) 件事全中的频率，就能反算这个矩到平方根误差。对任意固定的正间距，
\[
 \boxed{\qquad XP(\mathfrak F)=\sum_i p_i^h+O_h(\sqrt{K_h}),\qquad
        1+XP(\mathfrak F)\asymp_h K_h .\qquad}
 \tag{EPO63}
\]
在每个时间间隙中选一个分点，将整圆分成 \(h\) 个各含一次命中的核 \(H_j\)。记 \(D_0=\operatorname{diag}(p_i),\ T_0'=V D_0 V^*\)。取全同的短袖段作 EPO55，余下各袖段在两端作用到 \(V\) 后用 IW9 删去，故每个 \(H_j=T_0'+E_j,\ \|E_j\|_{\rm HS}\le C_h\)。展开 \(\operatorname{Tr}\prod H_j\)。含两件以上误差的项用两 HS，余者用算子范数，合为 \(O_h(1)\)。只含一件时将它循环移到首位，以
\[
 \|(T_0')^{h-1}\|_{\rm HS}\le
    \|T_0'\|_{\mathfrak S_{2h-2}}^{h-1}
    \le C_h\left(\sum_i p_i^{2h-2}\right)^{1/2}\le C_h\sqrt{K_h}
\]
支付。纯主项为 \(\operatorname{Tr}[(D_0^{1/2}V^*V D_0^{1/2})^h]\)。在 \(V^*V-I\) 上重作展开，只有一件差的项因正常列单位化而为零，余差 \(O_h(1)\)。最后普通圆总迹为 \(X+O(1)\)，归一改动有界。大 \(K_h\) 时吸收平方根便得两边比较，小 \(K_h\) 时用常数一。这里 \(K_h\) 只是原单位圆上的实得频率尺度，检验 EPO54 的费用不需要先识别每个号。

第七节同样可以用单片判据。把这 \(h\) 次测量都安排在一侧未读短弧中，整串长 \(<1/8\)，不碰中央短窗。仍将其中一份反读到普通圆的标准位置。用 \(d=1,\ s=r\) 的普通谱定义 EPO57 的 \(\rho_\tau\)，EPO59 不除以 \(q\) 即给 \(D_r\) 本身的上端。对某个固定 \(h\)，若 \(\tau\downarrow0\) 且
\[
     \rho_\tau(F^c)=o(1),\qquad
      1+\sum_i p_i^h\le W^{\kappa/2},
       \qquad\Longrightarrow\qquad R/U\longrightarrow\infty .
 \tag{EPO64}
\]
这里的 \(R\) 指用此筛法按 EPO40 选出的偶数。EPO40 取 \(K=1+XP(\mathfrak F)\)，EPO63 给所需的原概率费用，EPO59 给 \(D_r=o(1)\)。在第七节的中央短窗里不作这组重复测量。该节的带宽仍按 EPO41 选择，和这里的整数 \(h\) 没有关系。

## 十　同轮交叉核对、物理标尺和边界

* [CH6–9、15–27](../physical-channel195/README.md) 的链式中 \(J_{jk}\) 取正号，\(J^V_{jk}\) 取负号。缺口前的联合积近似只在漏给两侧各一处时使用。取 \(b=1,\ h\asymp U^{-1/3},\ n\asymp U^{1/3}\) 且维持 CH 的间距比例，EPO41 使 CH22 的平衡尺度上端成为 \(\exp[-c R U^{2/3}]\)。这是外配重的尺度，未改裸耦合。CH17 的交错并集按 \(2^n\) 付，因为所有真子集都已在同一事件上。
* [NCX18–32、56–59](../physical-central195/README.md) 把两端薄层的相关留在多数切口对上，NCX26 的完整墙比较还要付补缝的表。EPO41 落回原样本后可替代 NCX4 的下端，但长柱筛选本身不能作为 NCX8 的外部资料。NCX56 只在成功限制上有精确链，不能把该链的上根搬入 EPO31。
* [DRB10–13、30–35、47](../physical-ribbon195/README.md) 在段内有共同的面号，整墙绕向位还需分组。逐点复矩阵受真核支配时才可用 DRB35 的质量。EPO47 在筛前热空间上取 Gram，不能用来替代给墙后的低秩积分。两行昂贵也不代表整段换票慢，DRB47 的 \(N\) 步独立积仍有 \((1+\rho^{2N})^p-1\to0\)。[ESP10、14、29、64](../physical-spine195/README.md) 的共同测试、裁切顺序、预测正负号及单臂备选项均保留。
* **紧致 \(U(1)\)。** 按 [G §9.2–4](../physical-group120/README.md)、[PE §12](../physical-pressure137/README.md)，每盒取 \(\beta=B_0\log(1/a_{\rm lat}), B_0>8\) 加细，保留磁分量，\(v_j=\coth(\pi j/32)\)。一色、三独立色 \(c=1,3\) 的 \(K(2)/\sqrt{K(1)K(3)}\) 上极限至多 \([4v_1v_3/(v_1+v_3)^2]^c\)，约 \(0.759396,0.437930\)。当 \(X\) 无界，三时费用不满足 EPO1。筛选不改变核查 EPO1 所用的迹。
* **三色自由 Maxwell。** 固定耦合，保留整数电磁通量，空间 \((x,Y_0,Z_0)\)，热长 \(\rho x\)，逐形状先连续化。固定 \(Z_0\)，\(x=Y_0\to\infty\) 时通量因子渐近 \([x/(\rho Z_0)]^3\)，三时比贡献 \(64/27\)。固定 \(Y_0,Z_0\) 只令 \(x\to\infty\)，热秩有界。去谐和的一根横模取 \(N_x=x/a_{\rm lat}, n=Y_0/a_{\rm lat}\)，\(Y_0 E_\gamma=2n\operatorname{arsinh}\sin(\pi/N_x)\)。同比方盒趋 \(2\pi\)，反动量双模 \(4\pi<32\)。固定 \(Y_0\) 后只拉长 \(x\) 则趋零。[NC42](../physical-corridor189/README.md) 的预测率在前一种至多 \(2/3\)，后一种反而趋一。
* **等边 Banks–Zaks 候选及热 \(\mathcal N=4\)。** 固定比例放大若首根归零正热表趋同一有限极限，\(X\) 有界。两档不同正热根 \(u,v\)，重数 \(p,q\)，对三时差贡献 \(pquv(u-v)^2\)。两味伴随 Dirac 的形式两圈因子 \(2-40u\) 在 \(1/20\) 消失，不能据此判相。热 \(\mathcal N=4\) 的平坦方向、迹有限性与反周期自旋结构的换轴须另验。超迹不能供 EPO7 的换轴正比较。
* **固定临界厚度。** \(Z_c=1/T_c\) 固定时 \(Z_c/u_n\to0\)，对应三维 Ising 的解禁闭临界几何离开正紧形状。固定裸热层数只给 \(N_\tau a_{\rm lat}\to0\)。即使远离临界，固定短厚度并扩大旁向也可使两片亲和度趋零。零场开链 \((\tanh\beta)^j\) 逐项正，对 \(j\to\infty\) 没有正下端。
* **紫外与两种时间。** 当 \(\beta\asymp\log L\)，有 \(4\sin^2(\pi/L)\ll1/\beta\)，物理平方单位另乘 \(a_{\rm lat}^{-2}\)。正余弦对的逐点平方和相同，不能把 \(k=\pi/2\) 的辅助根 \(8\sin^2(k/2)=4\) 当作最低频率下端。对 \(f=ae^{-vt}+be^{-wt}\)，\(ff''-(f')^2=ab(v-w)^2 e^{-(v+w)t}\)。共同输入 (29) 是两根同参、整色逐边对保和的扫描。(54)–(56) 是共同系数空间的硬号可见性。(57)–(59) 要保留乘子导数 \(d\chi\)、有序色括号和全部混合项，距离矩不能代替局部可测性。(60) 的正失配与极慢分支用同批 Gram。上述辅助扩散时间与本稿的真实热时间分开。EPO47 也未替代 (60) 的 Gram。

仍没有排除正模局部占用广泛分散、可辨权慢增、不可辨的全部移动权、固定号或全零动量根堆积。EPO62 只用给定量子态的普通切片概率，它的充分集中仍待证明。本稿没有给出单尺度 32、统一物理正隙或指定相存在性的证明。

## 十一　离线复算

在项目根及本目录分别运行

~~~sh
OPENBLAS_NUM_THREADS=1 python3 -IB math_tools/handoffs/2026-12-15/physical-pole196/check.py --lean
OPENBLAS_NUM_THREADS=1 python3 -IB check.py --lean
~~~

[check.py](./check.py) 只用标准库，核对 64 个连续式号及相对链接。双向读迹用带两处可变边界与分排筛选的二元小格，检验 336 组双向迹、24 组带移位的换轴和 76,032 个折回格的两向邻接。另有 864 组非对易换位、124 次换隙奇投影、3,584 个后验尾部原子、1,260 次阈值筛法、1,440 组高模 Gram、32,256 条时间路径、972 次矩目标对照和 180 项循环迹展开。传递和有限概率恒等式用整数或有理数，熵、二阶特征值及物理比值另用浮点。小格只检验换轴和符号，没有用它拟合 Wilson 首指数。

[Audit.lean](./Audit.lean) 在 Lean 4.32.0 单线程、警告作错下逐一打印 111 条定理的公理，限于标准三项。直接读取 VerifiedCore 已有的依赖缓存。覆盖带对合的矩阵迹换位、有序三次展开、非交换幂差、余量、存活降权、阈值、反射和若干有限矩不等式。无限维热核、同史限序、先前各稿输入以及实际占用条件仍由正文列明，未作完整形式化。
