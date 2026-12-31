# 质量方差的累计比较可抵扣负超额

本节加强 [COMPARISON (51)](COMPARISON.md) 的常数和误差方向。仍取 [MASS (35)](MASS.md) 的正标量 \(W\)、\(q,v,b_t,\mathcal V\)，\(m=m_W=m_D\)。令
\[
 V_0=24-(45\pi/32)^2,\quad
 \epsilon_+=[\mathcal V-V_0]_+,\qquad
 \epsilon_-=[V_0-\mathcal V]_+,\qquad
 e=\epsilon_+-\frac4{V_0}\epsilon_- .
\]
记 \(R_1 f(t)=\int_1^\infty f(tu)\,du/u^2\)，\(A_T(t)=\int_T^t e(s)\,ds/s\)。则每个 \(0<T<t\) 有
\[
 \boxed{\displaystyle
       \log\frac{T^6 W(T)}{t^6 W(t)}
          \le m(t-T)+ R_1 A_T(t)+8 .}                            \tag{106}
\]
特别对混合读者，右侧移项后除 \(2(t-T)\) 即给每相全谱下界。且若有
\[
       A_T(t)\le \log\log t+\log\log\log t+O(1)                   \tag{107}
\]
对全部充分大的 \(t\) 成立，便有共同正隙。因为 \(R_1\) 总量一、对数矩有限，(107) 也适用于 \(R_1 A_T(t)\)。若 \(m=0\)，(106) 将给 \(t^6 W(t)\gtrsim 1/(\log t\log\log t)\)，与 [LIFT (4)](LIFT.md) 矛盾。

与只收正超额的 (51) 相比，首项系数 \(5/6\) 可改成 1，低于门槛的部分还可抵扣 \(4/V_0\) 倍。这里的常数 8 有余量。两个积分系数在下文所述**对所有正标量壳曲线、所有时间窗统一的比较式**中都是最优的。未宣称 (107) 在实际 Wilson 表上成立，也未宣称对某一固定长距类的累计临界系数已经最优。

## 1　把 Abel 校正的导数分离出来

令点号为 \(d/d\log t\)，定义
\[
 \begin{split}
 D(u)&=B(u)-2uB'(u),\qquad
 D_t=\int_1^\infty D(u)\frac{W(tu)}{W(t)}du,\\
 g_t&=(2q-3)b_t-b_t^2,\qquad
 b_p^0=\int_1^\infty B(u)u^{-p}du,\quad D_p^0=\int_1^\infty D(u)u^{-p}du,\\
 g_p^0&=(2p-3)b_p^0-(b_p^0)^2,\qquad \beta=b_6^0 .
 \end{split}
\]
有 \(0\le D\le B\le2/\pi<1\)。上界直接来自 \(B\) 的正积分及非降性。下界可在 \(z=1-u^{-2}\) 展开 \(B=\sum c_j z^j\)，\(D\) 的第 \(j\) 个系数为
\[
         (1+4j)c_j-4(j+1)c_{j+1}\ge0,
\]
这正是 [COMPARISON (47)](COMPARISON.md) 的系数比。令 \(s=tu\) 后对 \(b_t\) 求导，得到
\[
 \dot b_t=(q-1)b_t-B(1)-\int_1^\infty uB'(u)W(tu)du/W(t),
 \qquad
 g_t=2\dot b_t+\tfrac34-D_t-b_t^2 .                               \tag{108}
\]
因 \(uB'\le B/2,\ q\ge2,\ W(tu)/W(t)\le u^{-2}\)，全部余项积分和上述求导合法。此恒等式也适用于任意连续斜率 \(q\ge2\) 所生成的正函数，概率解释只在原 \(W\) 上用。

精确常数为 \(b_2^0=1/2,\ g_2^0=1/4,\ g_6^0=V_0-15/4<3/4\)。第一项由 (35) 的无质量标量壳给出，亦可从正质量壳取极限。记
\[
             \ell=\frac{g_6^0-g_2^0}{4}
                  =\frac{V_0-4}{4}\in(0,1/8).
\]
特别 \(1/(1+\ell)=4/V_0\)。

## 2　用截断斜率估低于门槛的部分

写 \(d=q-6,\ n=[-d]_+,\ \bar q=\min(q,6)=6-n\)。则 \(0\le n\le4\)。把 \(b_t,D_t,g_t\) 中的斜率和未来比值换成
\[
 \bar q(t),\qquad
 \bar r(t,u)=u^{-6}\exp\!\left[\int_1^u n(tz)\frac{dz}z\right].
\]
以横线表示所得量。由于 \(\bar r\ge W(tu)/W(t)\) 且 \(\bar r\ge u^{-6}\)，有
\[
 L_t:=D_t-D_6^0+b_t^2-\beta^2\le
     \bar L_t:=\bar D_t-D_6^0+\bar b_t^2-\beta^2,\qquad
     \bar L_t\ge0 .
\]
由 \(q\ge2,\ b_t\le1/2\)，\(g\) 关于 \(b\) 非降。在 \(q<6\) 时 \(g_t\le\bar g_t\)。在 \(q\ge6\) 时 \(\bar g_t\ge g_6^0\)。由 \(\dot q=q-v\) 和 (35) 几乎处处得
\[
 \begin{split}
   \dot n &\ge n-(\bar g_t-g_6^0)-\epsilon_- ,\\
   \frac d{d\log t}(n+2\bar b_t)
              &\ge n+\bar L_t-\epsilon_- .
 \end{split}                                                       \tag{109}
\]
第二式对横线量应用 (108)。在 \(q=6\) 的集合上正部导数几乎处处为零，第一式仍成立。由 \(0\le n+2\bar b_t\le5\)，以下积分都取 \(ds/s\) 于 \([T,t]\)，有
\[
                     \int n+\int\bar L\le\int\epsilon_-+5.
\]

另一方面记 \(F(u)=D(u)+(1/2+\beta) B(u)\)，则 \(0\le F\le2\) 且
\[
 \begin{split}
   \bar L_t
     &\le \int_1^\infty F(u)u^{-6}
             \int_1^u z^4 n(tz)\frac{dz}z\,du
        =\int_0^\infty K(y)n(te^y)dy,\\
   K(y)&=e^{4y}\int_y^\infty e^{-5x}F(e^x)\,dx .
 \end{split}
\]
所用不等式是把 \(\exp(\int n)-1\) 展开为一次积分，用 \(n\le4\) 控制指数因子。由 (108) 用于 2 和 6 两个精确幂，
\[
     \int_0^\infty K(y)dy
       =\frac{D_2^0-D_6^0+(1/2+\beta)(1/2-\beta)}4
       =\ell,\qquad K(y)\le\tfrac25 e^{-y}.
\]
因此 \(\int\bar L\le\ell\int n+8/5\)，右端多出的项来自每个增量 \(y\) 最多越过右边界 \(y\) 且 \(n\le4\)。这与 (109) 合用给
\[
           \int\bar L\le\frac{\ell}{1+\ell}\int\epsilon_-
                                 +\frac{5\ell+8/5}{1+\ell} .     \tag{110}
\]

## 3　边界代价及常数

由 (108)、(35) 有
\[
     d=\mathcal V-V_0+\dot d-2\dot b_t+L_t .
\]
积分后用 (110) 即得
\[
 \int_T^t d(s)\frac{ds}s
   \le A_T(t)+d(t)-d(T)-2b_t+2b_T+\frac{5\ell+8/5}{1+\ell}.
\]
初端由 (35) 的 \(\mathbb E_T X\ge mT\) 得 \(-d(T)+2b_T\le -mT+5\)。末端由 \(q=mt+R_1v,\ g_t\ge0\) 得
\[
          d(t)=mt+R_1(\mathcal V-V_0+g_6^0-g)(t)
                             \le mt+R_1 e(t)+3/4 .
\]
所用卷积有限。\(R_1v\) 有限由 \(\dot q=q-v,\ q(t)/t\to m\) 得到。\(R_1 g\) 有限可由 (108) 中有界的 \(b_t,D_t\) 对导数一项分部积分得到，继而 \(R_1\mathcal V\) 也有限。因
\[
   A_T(t)+R_1 e(t)= R_1 A_T(t),\qquad
   5+3/4+5/8+8/5=319/40<8 ,
\]
即得 (106)。

## 4　两种边界测试

在统一的 (106) 中若把正超额系数降至 \(a<1\)，取精确幂 \(W(t)=t^{-p}\)，\(p>6\)。它有四维正标量谱且 \(\int_1^\infty t^5 W(t)dt<\infty\)。固定 \(T\) 后令 \(t\to\infty\)，需 \(p-6\le a[V(p)-V_0]\)。由 \(V(p)=p-9/4+g_p^0,\ 0\le g_p^0\le3/4\)，再令 \(p\to\infty\) 矛盾。若还要求固定的八次幂紫外首项，可将低端幂谱截到质量 1，在高端拼上所需固定紫外谱。其长距矩按同样的幂律收敛，首项不变。

若将负超额抵扣比例增至 \(b>4/V_0\)，取单个正质量 \(m\) 的标量壳 \(W=\Delta(t;m^2)\)，则 \(\mathcal V\equiv0\)。固定 \(T=1,\ t=m^{-1/2}\)，令 \(m\downarrow0\)。左端为 \(-4\log t+o(1)\)，而右端为 \(-bV_0\log t+O(1)\)，不可能对所有小质量共用同一有限加法常数。每个测试都满足低端可积性。这个边界例只针对统一比较中的比例。

## 5　随时间缓降的比较幂

任给非增的 \(C^1\) 函数 \(p(t)\ge6\) 于 \([T,\infty)\)。置
\[
     \frac{d\log w}{d\log t}=p(t)-6,\qquad
     r(t)=\mathcal V(t)-V(p(t))+\dot p(t),\qquad
     e(t)=[r(t)]_+-\frac4{V_0}[-r(t)]_+.
\]
用这个 \(e\) 定义 \(A_T\)。则
\[
 \boxed{\displaystyle
     \log\frac{T^6 w(T)W(T)}{t^6 w(t)W(t)}
         \le m(t-T)+R_1 A_T(t)+2p(T)-4 .}                        \tag{111}
\]
可去掉 \(r\) 中非正的 \(\dot p\) 项，所得界只会更宽。例如 \(w=\log t\) 时有 \(p=6+1/\log t\)，保留 \(\dot p\) 则 \(r\) 恰好是 [MASS (33)](MASS.md) 的左减右。在此情形只需
\[
          A_T(t)\le \log\log\log t+\log\log\log\log t+O(1)       \tag{112}
\]
于全部充分大的 \(t\)，仍推出 \(m>0\)。这相当于在保留首个尖锐对数修正后，允许再付两级累计对数超额。无隙时 (111)、(112) 会给 \(t^6W(t)\gtrsim1/(\log t\,\log\log t\,\log\log\log t)\)，违反可积性。

为证 (111)，逐时取 \(d=q-p,\ n=[-d]_+,\ \bar q=\min(q,p)\)，按照 \(\bar q\) 的积分定义 \(\bar r(t,u)=\exp(-\int_1^u\bar q(tz)dz/z)\)。在 \(L,\bar L\) 中改以 \(D^0_{p(t)}, b^0_{p(t)}\) 为参照。因为 \(p\) 非增，\(\bar r(t,u)\ge u^{-p(t)}\)。式 (108) 对真实和截断斜率均成立。精确幂的恒等式 \(g_p^0=3/4-D_p^0-(b_p^0)^2\) 只在给定时间取参数值，无需对它求导。故 (109) 对 \(r\) 的负部仍原样成立，且其边界代价至多 \(P-1\)，其中 \(P=p(T)\)。

证明 (110) 所需的核在任一 \(p=p(t)\ge6\) 上为
\[
 K_p(y)=\int_y^\infty e^{-x}e^{-(p-2)(x-y)}
         [\,D(e^x)+(1/2+b_p^0)B(e^x)\,]\,dx\le K_6(y)=K(y).
\]
这是把 \(\bar r/u^{-p(t)}\) 的指数中 \(p(t)-\bar q(te^y)\) 先上界为 \(p(t)-2\)，再展开一次，仍保留导数因子 \(p(t)-\bar q(te^y)=n(te^y)+p(t)-p(te^y)\)。第一项在积分时越过右端的代价至多 \((P-2)y\)，第二项在整个区间积分至多 \((P-6)y\)，由 \(p\) 的单调性和有界总变差得到。于是
\[
        \int\bar L\le\ell\int n+\tfrac25(2P-8).
\]
合用 (109) 后，(110) 的额外常数可换为 \(((P-1)\ell+(2/5)(2P-8))/(1+\ell)\)。初端代价为 \(P-1\)，末端用 \(R_1(p-\dot p)=p\) 及 \(g_p^0\le3/4\)，仍至多 \(3/4\)。所有额外常数之和至多
\[
            P-1+3/4+(P-1)/8+(2/5)(2P-8) <2P-4 .
\]
这证明 (111)。

