# 固定四种空间、三个热时长，直接检验共同正隙

本页完全在 [DISK](DISK.md) 的同一张普通实表上。
第 6 节给出只用 \(u,7u,49u\) 的版本。前五节的观测盒只用 \(u,16u,256u\)，既不用长宽比趋于无穷，也不需要单个盒的真空能。
这是本轮一个独立的长时判据。证明使用
[至少一条横轴无穷时的 (P3)](../../2026-12-12/physical-thermal85/PRESSURE.md)
和 [第 91 轮 COST (18)](../physical-pressure91/COST.md)。
不用本轮的形状平均、圆盘导数或数值对偶证书。

取 \(c=16,\ h=\log c\)。三元下标 \(ijk\) 为重数，\(i+j+k=3\)。
令
\[
 \begin{split}
 z_{ijk}(t,x)&=\log Z(tu,u^{\times i},(cu)^{\times j},(c^2u)^{\times k}),\\
 C_{ijk}(x)&=\frac{z_{ijk}(c^2,x)-(c+1)z_{ijk}(c,x)+c z_{ijk}(1,x)}{c-1}
                           \ \ge0,\\
 \mathcal A&=(256 C_{201}+480 C_{111}+737 C_{021}+ C_{003})/3375 .
 \end{split}                                                       \tag{X1}
\]
这里的 \(\mathcal A\) 直接用四种空间。\(C_{ijk}\) 等于大段割线斜率减去小段割线斜率后乘 \(c\)，
非负性是热时长凸性。\(c^2-(c+1)c+c=0\)，同一裸格上的体积减法完全相消。
原格的边数取 \(n,16n,256n\)，每次只用同一裸参数。先对每组固定形状取原两层极限。

**主要结论。** 无须另设长时上端，即有递推
\[
              \boxed{\qquad b(x)\le F(x)/120+\mathcal A(x)/10 .\qquad} \tag{X2}
\]
实际上右侧的 \(C_{003}\) 可以从这一步删去。再用四轴外推可得
\[
 \boxed{\quad
 \liminf_{X\to\infty}\frac{\int_0^X\mathcal A(x)\,dx}{\log X}<\log16
       \quad\Longrightarrow\quad\inf_\xi\Delta_\xi>0.
 \quad}                                                           \tag{X3}
\]
允许正幂增长时，对每个固定 \(\lambda>0\)，
\[
            \int_{x-1}^x\mathcal A=O(e^{\lambda x})
             \quad\Longleftrightarrow\quad b(x)=O(e^{\lambda x}). \tag{X4}
\]
两端可以同时改成小 \(o\)，且左端还推出 \(F,M\) 的同幂上端。
**即使目标幂任意小，仍用同一组固定盒。** (X4) 的隐含常数可依赖于 \(\lambda\)。
正幂上端不能直接当作 (X3) 的长时输入。未从原 Wilson 运行证出这些上端。

如能多读其余六种空间，定义
\[
 \mathcal B=(4096 C_{300}+3328 C_{210}+3632 C_{120}+3855 C_{030}
                            +16 C_{102}+47 C_{012})/3375 .
\]
对任意固定 \(0\le\sigma<1\)，沿同一列 \(X\to\infty\) 若
\[
   \int_0^X\mathcal A\le X^{\sigma+o(1)},\qquad
   \sup_{0\le s\le X}\int_0^s(\mathcal A-\mathcal B)
                    \le(a+o(1))\log X,\qquad a<(1-\sigma)\log16, \tag{X5}
\]
也有共同正隙。取 \(\sigma=0\) 并只用 \(\mathcal B\ge0\) 即含 (X3)。
此处 \(X\) 是物理长度的对数。

## 1　三次去掉长轴

写 \(g_i=u^4P(u^{\times i},\infty^{4-i})\)，故 \(g_0=0,\ g_3=b,\ g_4=F\)。
对 \(j=0,1,2\)，令
\[
 H_j(t)=t u^4P(tu,u^{\times(2-j)},\infty^{1+j}),\quad
 R_j(t)=H_j(t)-t g_{2-j},\quad
 E_j(t)=z_{2-j,j,1}(t,x)-c^{2+j}H_j(t).
\]
由 (P3) 和压强单调，
\(R_j\ge0,\ R_j(c)\le R_j(1)/c,\ R_j(1)=g_{3-j}-g_{2-j}\)，且 \(E_j\ge0\)。
在中间时长有
\[
                   E_j(c)\le F+[(j+1)c^{j+1}-1]b .
\]
确实，先去掉长度 \(c^2u\) 的一轴，损失是该轴的归一对数迹。
将该时间缩短为 \(u\) 并补回非负首指数，所得普通对数迹由
[伸盒 (20)](../physical-seed89/THREE.md) 上控为 \(F+(c^{j+1}-1)b\)。
再去掉其余 \(j\) 根 \(cu\) 横轴。每次已有一根轴无穷，按 (P3) 由 \(u\) 比到 \(cu\)，
去掉这一轴付出的压强差乘 \(u^4\) 至多 \(c^{-2}b\)。
原四体积乘子为 \(c^{j+3}\)，故其余各轴合计最多付 \(j c^{j+1}b\)。

把 \(z=c^{2+j}H_j+E_j\) 代入 (X1)。
线性项完全消去，保留两端的非负性，得
\[
 g_{3-j}-g_{2-j}\le
 \frac{c-1}{c^{j+1}(c^2-c-1)}C_{2-j,j,1}
 +\frac{c+1}{c^2-c-1}
     \left[c^{-j-1}F+(j+1-c^{-j-1})b\right].
\]
三式相加。令 \(s=\sum_{j=0}^2 c^{-j-1}=273/4096\)，吸收右端的 \(b\)
时余量为 \(1-(17/239)(6-s)=565793/978944\)。
除回后 \(F\) 系数为 \(4641/565793<1/120\)，
三个曲率系数与 \(\mathcal A\) 内各自权重之比最大为 \(50625/565793<1/10\)。
这证明 (X2)。特别有
\[
         F'\le F/30+(2/5)\mathcal A,\qquad
         F(x)\le e^{x/30}\left(F(0)+(2/5)\int_0^x\mathcal A\right)
                         \quad (x\ge0).                            \tag{X6}
\]
下一步消去 \(1/30\) 的固定增长项。

## 2　四根轴的线性外推

令 \(f_x(t_1,t_2,t_3,t_4)=\log Z(ut_1,ut_2,ut_3,ut_4)\)，\(T_a\) 代表在一根轴取值 \(a\)。
对 \(0\le z\le1\)，定义从 \(1,c\) 两点向 \(z\) 作线性外推的算子与其平移
\[
 P_z=\frac{(c-z)T_1+(z-1)T_c}{c-1},\qquad
 S_z=\frac{(c-z/c)T_c+(z/c-1)T_{c^2}}{c-1}.
\]
这里 \(P_0\) 只组合正时长，不需要零时长处有迹。置
\[
 E_z^*(x)=P_z^{\otimes4} f_x,\quad
 \Pi(x)=E_0^*(x),\quad E_1^*(x)=F(x).
\]
因 \(S_z^{\otimes4} f_x=E_{z/c}^*(x+h)\)，且
\(P_z-S_z=(1-z/c)(T_{c^2}-(c+1)T_c+cT_1)/(c-1)\)，
逐项替换四轴，精确得到
\[
 E_z^*(x)-E_{z/c}^*(x+h)=\mathcal B_z(x)-\mathcal A_z(x).
\]
右边各 \(C_{ijk}\) 的带符号权重为下面多项式的 \(U^iV^jW^k\) 系数，
\[
 (1-z/c)\sum_{\ell=0}^3
       \left(\frac{(c-z/c)V+(z/c-1)W}{c-1}\right)^\ell
       \left(\frac{(c-z)U+(z-1)V}{c-1}\right)^{3-\ell}.           \tag{X7}
\]
在 \(z=0\) 恰为 \(\mathcal B-\mathcal A\)。按同样的两组重数分拆，
全区间上
\[
 \begin{split}
  0\le\mathcal B_z\le(1+z/26)\mathcal B,\qquad
      &0\le\mathcal A_z,\\
  |\mathcal A_z-\mathcal A|+|\mathcal B_z-\mathcal B|
      &\le C z(\mathcal A+\mathcal B),\\
                   |E_z^*(x)-\Pi(x)|&\le C z F(x). 
 \end{split}                                                       \tag{X8}
\]
第一行的有限有理校验在 [boxes.py](boxes.py)。
每个系数多项式除以它在 0 处的非零值，所得次数至多 4。
逐个检查它的四次 Bernstein 系数非负，属于 \(\mathcal B\) 的再对 \(1+z/26\)
减去它的多项式作同样核验。后两行只用固定多项式的一阶差，
和 \(0\le f_x(1^{\times(4-j)},c^{\times j})\le c^j F(x)\)。
特别地
\[
                        \Pi(x+h)-\Pi(x)=\mathcal A-\mathcal B .  \tag{X9}
\]

## 3　从四个非负输入控制其余六个

对非负整数 \(n\)，以 \(A_n,B_n,F_n,\Pi_n\) 表示
\(\mathcal A,\mathcal B,F,\Pi\) 在 \([nh,(n+1)h]\) 上的积分，
\(T_n=\sum_{i<n} B_i\)。
固定 \(N\ge n\)。在第 \(n\) 段取 \(z=1\)，以后每次平移 \(h\) 将 \(z\) 除以 \(c\)。
对 (X7) 的外推等式与 (X9) 作差再相加，用 (X8)，得
\[
 \begin{split}
 |F_n-\Pi_n|&\le C c^{n-N}F_N+
                   C\sum_{i=n}^{N-1}c^{n-i}(A_i+B_i),\\
 0\le F_n&\le\Pi_0+\sum_{i<n} A_i -T_n+C c^{n-N} F_N\\
    &\hspace{14mm}+\sum_{i=n}^{N-1} \min(1,Cc^{n-i})A_i
                      +\frac1{26}\sum_{i=n}^{N-1}c^{n-i}B_i .       \tag{X10}
 \end{split}
\]
第二式的关键在于未来每段的正误差只需
\((\mathcal B_z-\mathcal B)+(\mathcal A-\mathcal A_z)
\le (z/26)\mathcal B+\mathcal A\)。
没有将 \(\Pi\) 假作非负。

令 \(U=1+|\Pi_0|+\sum_{i<N} A_i\)，\(K_n=U+C8^{n-N}F_N\)。
由 \(B_i\le T_{i+1}\)，对 \(0\le n\le N\) 作最大值比较，
\[
 \max_{n\le N}\frac{T_n}{K_n}\le
 1+\frac8{26}\sum_{j=0}^{\infty}(8/16)^j
                   \max_{n\le N}\frac{T_n}{K_n}.
\]
乘子 \(8/13<1\)，故
\[
           T_n\le(13/5)(U+C8^{n-N}F_N).                           \tag{X11}
\]
由 (X6) 和 \(F'\le4F\)（最后一段），
\(F_N\le C'e^{Nh/30}(1+\sum_{i<N}A_i)\)。
于是在 \(n\le N/2\) 有 \(T_n\le C''U\)。
此外 (X10) 第一行还给出
\[
      \sum_{n\le N/2}\int_{nh}^{(n+1)h}|F-\Pi|\le C'''U .        \tag{X12}
\]
这里在积分前逐项取绝对值，(X10) 第一行证明不变。
对 \(i<N/2\) 先求几何和再用 (X11)；
对 \(i\ge N/2\) 用 \(B_i\le T_{i+1}\le C(U+8^{i+1-N}F_N)\)。
额外的 \(F_N\) 项合计为 \(O(8^{-N/2} F_N)\)，已被 (X6) 吸收。

还需要控制 \(F\) 的上升量。记 \(V_1(x)=f_x(c,1,1,1)\)，
有 \(F'\le4(V_1-F)/(c-1)\)，由时间凸性成立。
(X12) 中 \(F\) 换成 \(V_1\) 同样成立。确实第一次外推用参数
\((c,1,1,1)\)，以 \(P_c=T_c\) 及 \(S_c=T_c\) 读第一轴，其余照旧。
以后各步所有参数都除以 \(c\)。四重差展开后，各权重与全零参数的差
均为 \(O(c^{n-i})\)，仍乘同一组十个 \(C_{ijk}\)，它们在
\(\mathcal A+\mathcal B\) 内权重都严格为正。
末段同样用 \(O(c^{n-N}F_N)\) 控制，故只需改变常数。因此
\[
    \int_0^{Nh/2} \left(|F-\Pi|+(F')_++\mathcal A+\mathcal B\right)
                                                       \le C U . \tag{X13}
\]

## 4　不用随时间增长的长宽比

取 (X5) 的一列和 \(N=\lfloor X/h\rfloor\)，则 \(U\le X^{\sigma+o(1)}\)。
由 (X9)，每个 \(0\le s\le Nh/2\) 满足
\[
         \frac1h\int_s^{s+h}\Pi
             =\frac1h\left(\Pi_0+\int_0^s(\mathcal A-\mathcal B)\right)
             \le (a/h+o(1))\log X .
\]
由 (X13) 在 \([0,Nh/2]\) 分成 \(\lceil (C+1)U\rceil\) 个等长段，
至少有一段使 (X13) 左边的相应积分不大于 1。
去掉该段左端长度 \(h\) 后，剩下区间 \(J\) 的长度
\(R\ge X^{1-\sigma-o(1)}\)。
对每个 \(t\in J\)，先以 \([t-h,t]\) 上 \(F\) 的平均和上升量估计 \(F(t)\)，得
\[
                       \sup_J F\le(a/h+o(1))\log X+O(1).
\]
而 [COST (18)](../physical-pressure91/COST.md) 所需的固定 \(L=c\) 的
\(\Phi_c=(c-1)D_c\) 满足
\[
           \Phi_c(x)\le(c-1) C_{030}(x-h).
\]
确实，右边是空间 \(u^3\) 上以时长 \(1/c,1,c\) 读出的两割线斜率差
乘以 \(c-1\)，用凸性即可。所删去的左端长度正好够这个平移，
故 \(\int_J\Phi_c=O(1)\)。
因 \(a/h<1-\sigma\)，有 \(\sup_J F\le a'\log R+O(1)\) 对某个 \(a'<1\) 成立。
应用 (18) 取 \(v=0\) 即证 (X5)，从而 (X3) 成立。

## 5　任意小的正幂与序列降阶

先证 (X4) 的正向。若 \(\lambda>1/30\)，在 (X6) 第一式以
\(e^{-x/30}\) 作积分因子，按单位段求和即得 \(F=O(e^{\lambda x})\)。
对剩下的幂，以下论证对全部 \(0<\lambda<3/4\) 都适用。
仍取 \(n<N\)，设
\[
  U_{n,N}=1+|\Pi_0|+\sum_{i<n} A_i+
        C\sum_{n\le i<N}8^{n-i} A_i+C 8^{n-N}F_N .
\]
统一增大固定 \(C\) 后，(X10) 的第二式给
\[
 \max_{n\le t\le N}8^{n-t} T_t
       \le U_{n,N}+\tfrac8{13}\max_{n\le t\le N}8^{n-t}T_t .
\]
这里 \(t\) 为整数。对 \(n\le i<t\) 用 \(8^{n-t}\le8^{n-i}\)，
对 \(i\ge t\) 用 \(8^{n-t}c^{t-i}\le8^{n-i}\)。
代回同一式得 \(F_n\le C' U_{n,N}\)。
由 (X6) 第一式和假设，任意 \(\max(\lambda,1/30)<\mu<3/4\)
均有 \(F_N=O(e^{\mu Nh})\)。所以可固定 \(n\) 令 \(N\to\infty\)，得到
\[
             F_n\le C''\left(1+\sum_{i<n}A_i+
                                      \sum_{i\ge n}8^{n-i}A_i\right).
                                                                    \tag{X14}
\]
因 \(e^{\lambda h}<8\)，求和给出 \(F_n=O(e^{\lambda n h})\)。
用 \(F'\le4F\) 在每点前一单位段平均即可得到 \(F(x)\) 的相应上端。
两段求和在小 \(o\) 时仍保留小 \(o\)，只需先分出固定初段。

反向由 \(F'\le4b\) 得 \(F=O(e^{\lambda x})\)。
每个固定输入盒有 \(0\le z_{ijk}(t,x)\le c^8 F(x)\)，故
\(F\) 上端蕴含 \(\mathcal A\) 的同幂上端。另一方面 \(b\le F\)，且
\(M\le b+2[\log Z(u/2,u,u,u)-F]\)，由割线和伸盒可知
\(M(x)\le C[F(x)+F(x-\log2)]\)。
这些步骤同样保留小 \(o\)，证明 (X4)。

还有只沿一列的结论。若
\(\liminf_{X\to\infty} e^{-2X}\int_0^X\mathcal A=0\)，
则 \(b,F,M=o(u^2)\) 在整个冷尾成立。
在 (X6) 第一式按积分因子积分，对 \([0,X-H]\) 用
\(\mathcal A(x)=O(e^{2x})\)，后段用所给的子列。
于是 \(\liminf e^{-2X}F(X)\le C e^{-(2-1/30)H}\)，令 \(H\to\infty\)。
由 \(F\ge b\ge A u^2\)，[AREA](AREA.md) 的 \(A=0\)，即得结论。
这一项只需要 (X1) 中前三种空间，因 (X2) 不依赖 \(C_{003}\)。

## 6　把最大边从 \(256u\) 缩到 \(49u\)

(X3)–(X5) 均可改用 **\(c=7\)**，其中 \(\log16\) 换成 \(\log7\)。
所有 \(C_{ijk}\) 仍按 (X1) 以新的 \(c\) 定义，权重换成
\[
 \begin{split}
 \mathcal A&=(49 C_{201}+84 C_{111}+134 C_{021}+ C_{003})/216,\\
 \mathcal B&=(343 C_{300}+196 C_{210}+266 C_{120}+300 C_{030}
                                   +7 C_{102}+20 C_{012})/216 .
 \end{split}
\]
(X2) 及 (X6) 的微分式分别换成
\[
     b\le\tfrac{27}{200}F+\tfrac25\mathcal A,\qquad
     F'\le\tfrac{27}{50}F+\tfrac85\mathcal A .                      \tag{X15}
\]
这里同样可在 (X15) 中删去 \(C_{003}\)。

**保留真空扣项。** 令 \(p_{j+1}=u^4P((cu)^{\times(j+1)},u^{\times(2-j)},\infty)\)。
按照第 1 节，先去掉 \(c^2u\) 的一轴，将它的归一对数迹时间缩至 \(u\) 后，
可从伸盒上端中减去 \(c^{j+1}p_{j+1}\)。
由于 \(p_{j+1}\ge g_{2-j}\)，这一笔损失至多
\(F-b+c^{j+1}(b-g_{2-j})\)。
去掉其余 \(j\) 轴时，在每次 (P3) 的起点，按 \(u^4\) 归一的压力至多 \(b\)，
且去掉该轴后的压力至少为 \(g_{2-j}\)，因为一直保留 \(2-j\) 根长度 \(u\) 的轴。
故全部损失满足
\[
                       E_j(c)\le F-b+(j+1)c^{j+1}(b-g_{2-j}).
\]
令 \(X_{-1}=0,\ X_j=b-g_{2-j},\ a=(c+1)/(c^2-c-1)\)。
用该上端重做第 1 节，得
\[
  (1-(j+1)a)X_j\le X_{j-1}+a c^{-j-1}(F-b)
               +\frac{c-1}{c^{j+1}(c^2-c-1)}C_{2-j,j,1}.
\]
\(a=8/41\)，各除数严格为正。三次代回后，移项并除回 \(b=X_2\) 的系数，
\(F\) 和 \(\mathcal A\) 的系数分别至多
\(148264/1110379<27/200\) 与 \(2178576/5551895<2/5\)，证明 (X15)。

**收敛常数。** 在 (X8) 把 \(z/26\) 换成 \(2z/7\)，且在 \(z=1\)
可换成 \(2/25\)。[boxes.py](boxes.py) 作同一有理验证。
在 (X10) 的最后一项，\(i=n\) 用 \(2/25\)，其余 \(i>n\) 用
\((2/7)7^{n-i}\)。在 (X11)、(X14) 的比较中，把底数 8 换成 3，(X11) 的前因子相应由 \(13/5\) 变为 \(350/41\)。
两处的收缩因子均为
\[
            \frac6{25}+\frac67\sum_{j\ge1}(3/7)^j
                     =\frac6{25}+\frac9{14}<1 .
\]
因 \(7^{27/50}<3^{39/40}\)，(X11) 后凡取到 \(N/2\) 或 \(Nh/2\) 的地方，
均改为取到 \(N/40\) 或 \(Nh/40\)，相应尾项为 \(O(3^{-39N/40}F_N)\)。几何尾在这个范围内仍一致有界，
(X13) 的有效长度仍占固定正比例。第 4 节用的 \(\log R\)
只改变固定加项，(X5) 仍成立。第 5 节 (X14) 可用的幂改为
\(0<\lambda<\log 3/\log 7\)，与 (X15) 可直接覆盖的
\(\lambda>27/50\) 有重叠。全部正幂和序列降阶结论随之保留。

## 7　只看一个时刻的二次幂系数

在 (X15) 和 (X2) 中均可只保留第一、二、三项。
分别记这样的正组合为 \(\mathcal A_7^{(3)},\mathcal A_{16}^{(3)}\)。
由 [AREA](AREA.md) 的 \(A=\lim u^2P(u,\infty^3)\)，
\(b/u^2\ge A,\ \limsup F/u^2\le\gamma A,\ \gamma<5.16660\)，直接有
\[
 \begin{split}
  \liminf_{x\to\infty}\mathcal A_7^{(3)}(x)/u^2
       &\ge\tfrac52(1-27\gamma/200)A\ \ge .756 A,\\
  \liminf_{x\to\infty}\mathcal A_{16}^{(3)}(x)/u^2
       &\ge 10(1-\gamma/120)A\ \ge 9.569 A .
 \end{split}
\]
故任一左端为零即有全尾 \(b,F,M=o(u^2)\)，连长度一的窗口都不必要求。
反之 \(A=0\) 时两组全部固定盒均为 \(o(u^2)\)，因为压强单调给
\(0\le z_{ijk}(t,x)\le c^8 F(x)\)。这也给第 5 节末尾子列条件的另一证明。
