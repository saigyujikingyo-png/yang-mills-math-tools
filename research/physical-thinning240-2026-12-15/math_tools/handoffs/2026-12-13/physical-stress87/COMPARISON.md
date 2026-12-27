# 方差超过门槛的部分如何扣入质量下界

下文 (46) 是逐点定量界。对累计误差，另见 [CUMULATIVE (106)–(112)](CUMULATIVE.md) 的加强结果。

沿用 [MASS (33)–(38)](MASS.md) 的 \(W,q,v,\mathcal V,V\)，令 \(m=m_D\)。以下是另一条证明路线，同时给出定量下界。取 \(T>0\)，在 \(t\ge T\) 任取非增的 \(C^1\) 函数 \(p(t)\ge6\)。点号表示对 \(\log t\) 求导。定义
\[
 \begin{split}
 e(t)&=[\,\mathcal V(t)-V(p(t))+\dot p(t)\,]_+,\qquad
 R_b f(t)=\int_1^\infty f(tu)u^{-b}\,\frac{du}{u},\\
 \lambda&=(11-\sqrt{61})/4,\qquad \Lambda=(11+\sqrt{61})/4,\\
 \mathcal E(t)&=\left[\frac{9/2-\lambda}{\Lambda-\lambda}R_\lambda+
                 \frac{\Lambda-9/2}{\Lambda-\lambda}R_\Lambda\right]e(t).
 \end{split}
\]
两个系数均为正，误差积分允许无穷。置
\[
 F(x)=\begin{cases}\tfrac74 x^\lambda,&0\le x\le1,\\
                    x+\tfrac34,&x\ge1.
       \end{cases}
\]
则每个 \(t\ge T\) 有
\[
 \boxed{\displaystyle
       [q(t)-p(t)]_+\le F(mt)+\mathcal E(t),\qquad
       \Delta_\xi\ge\frac1{2t}F^{-1}\!\left([q(t)-p(t)-\mathcal E(t)]_+\right).}       \tag{46}
\]
右式取混合读者时适用于同一提取的每一相。单相读者则用于该相。尤其当方差在 \(t\ge T\) 都通过相应上界时，\(\mathcal E=0\)。此时例如 \(q(t)-p(t)\in(0,7/4]\) 给 \(m\ge [4(q(t)-p(t))/7]^{1/\lambda}/t\)。

## 正核比较

先用 [MASS (36)](MASS.md) 的正核。有
\[
        B(u)\le\tfrac38 u^{1/2}\qquad(u\ge1).                     \tag{47}
\]
确实在 \(z=1-u^{-2}\in[0,1)\) 展开 \(B\)。常数项为 \(3/8\)，相邻正系数比
\((j+3/2)(j+1/2)/[(j+1)(j+3)]\le(j+1/4)/(j+1)\)。右边对应 \((1-z)^{-1/4}\)。记 \(b^0_p=\int_1^\infty B(u)u^{-p}\,du\)，于是
\[
 g_p(0)=(2p-3)b^0_p-(b^0_p)^2\le3/4 .
\]

令 \(d=q-p,\ a=[d]_+\)。由 \(p\) 非增，
\[
 \frac{W(tu)}{W(t)}\ge u^{-p(t)}
                \exp\left[-\int_1^u a(tz)\,\frac{dz}z\right].
\]
在 (35) 中 \(b_t=\int B(u)W(tu)du/W(t)\)。用 \(1-e^{-x}\le x\) 及 (47)，交换非负积分，得
\[
 (2p-3)(b_p^0-b_t)
 \le(2p-3)\int_1^\infty B(u)u^{-p}\!\int_1^u a(tz)\frac{dz}z\,du
 \le\tfrac34 R_{p-3/2}a(t)\le\tfrac34 R_{9/2}a(t).
\]
当 \(d>0\)，\((2q-3)b_t-b_t^2\ge g_p(0)-(3/4)R_{9/2}a(t)\)，因为 \(0<b_t,b_p^0\le1/2\)。代入 (35)、\(\dot q=q-v\)，得几乎处处
\[
             \dot a\ge a-\tfrac34 R_{9/2}a-e .                   \tag{48}
\]
在 \(d\le0\) 处，正部的导数几乎处处为零，仍满足 (48)。

另有一个粗上界。由 (35) 的 \(q\ge2\) 和 \(b_t\le1/2\) 得
\(v\le\mathcal V+9/4\le p-\dot p+3/4+e\)。
正时间谱下缘给 \(\lim q(t)/t=m\)，积分 \(\dot q=q-v\) 得
\(q=mt+R_1v\)。所以
\[
                   a(t)\le mt+3/4+R_1e(t).                       \tag{49}
\]

若 \(\mathcal E(T)\) 有限，则
\[
         \mathcal E=R_1e+\tfrac34R_1R_{9/2}\mathcal E,\qquad
         \dot{\mathcal E}=\mathcal E-\tfrac34R_{9/2}\mathcal E-e .
\]
第一式在对数增量上就是卷积核的部分分式恒等式
\[
 \frac{z+9/2}{(z+1)(z+9/2)-3/4}
   =\frac{9/2-\lambda}{(\Lambda-\lambda)(z+\lambda)}
       +\frac{\Lambda-9/2}{(\Lambda-\lambda)(z+\Lambda)} .
\]
第二式用 \(\dot R_1 f=R_1 f-f\)。若 \(\mathcal E(T)=\infty\)，因 \(e\) 在有限正时间区间连续，所有后续时间的误差也无穷，(46) 仍成立。

## 比较至自然尺度

取任意 \(m'>0,\ m'\ge m\)。在 \(m't\ge1\) 上已由 (49) 有 \(a(t)\le F(m't)+\mathcal E(t)\)。在 \(m't<1\) 上，写 \(Y(t)=F(m't)\)，则
\[
                  \dot Y\le Y-\tfrac34 R_{9/2}Y .
\]
若把小 \(x\) 的幂函数延伸到全部 \(x>0\)，因
\((1-\lambda)(9/2-\lambda)=3/4\)，此式取等。真正的延伸将 \(R_{9/2}\) 的尾贡献减小，因为
\[
 \int_1^\infty (x+3/4)x^{-9/2}\frac{dx}x
     =\frac27+\frac16=\frac{19}{42}
         <\frac{7/4}{9/2-\lambda}.
\]
故取现在的一侧不等号。

令 \(Z=a-\mathcal E-Y\)。在 \([T,1/m']\) 内有 \(\dot Z\ge Z-\frac34 R_{9/2} Z\)，且其后 \(Z\le0\)。若该紧区间非空，令 \(M=\sup [Z]_+\) 于此区间。向右端积分得 \(Z(t)\le \frac34 M/(9/2)=M/6\)，故 \(M=0\)。最后取 \(m'\downarrow m\) 即得 (46)，包括 \(m=0\)。这个比较没有假设达到谱底的孤立质量，也没有预设 \(q\) 在无隙时有界。

## 可容许稀疏的坏时间段

若 \(p(t)=6+d\log w/d\log t\) 且 \(\int^\infty dt/(tw)=\infty\)，则在无隙假设下
\[
 \log\frac{t_0^6w(t_0)W(t_0)}{t^6w(t)W(t)}
   =\int_{t_0}^t d(s)\,\frac{ds}s
   \le\int_{t_0}^t \mathcal E(s)\,\frac{ds}s .
\]
误差卷积核总量为 \(6/5\)，所以只需
\[
                  \int_{t_0}^\infty e(s)\,\frac{ds}s<\infty        \tag{50}
\]
就会迫使左侧有共同上界。此时 \(t^6 w(t) W(t)\) 有严格正下界，违反 [LIFT (4)](LIFT.md)。因此混合表的 (50) 已足以证明共同正隙。它允许无限多段任意高的正超额。

对 \(p=6\) 还可允许无穷总超额。只要对所有充分大的 \(t\) 有
\[
 \int_{t_0}^t [\mathcal V(s)-V(6)]_+\,\frac{ds}s
    \le\frac56\big(\log\log t+\log\log\log t\big)+O(1),             \tag{51}
\]
就足以推出正隙。事实上将上式用于 \(tu\)，再对误差核积分。总量 \(6/5\) 抵消 \(5/6\)，而 \(\log u\) 的核矩有限，右侧多出的误差有界。于是在无隙假设下 \(t^6W(t)\) 至少为某正数除以 \(\log t\log\log t\)，仍违反 (4)。这里未主张累计阈值 \(5/6\) 最优。想保留 [MASS (34)](MASS.md) 的首阶临界系数，可先取 \(p=6+1/\log t\)，再只对超过 \(V(p)+1/\log^2t\) 的部分检验 (50)。

