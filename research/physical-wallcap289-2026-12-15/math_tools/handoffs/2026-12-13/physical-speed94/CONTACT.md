# 任意正格上，端片似然比的一个精确比较

**单独的核引理。** 设 \(P\) 为自伴、半正定、逐点非负的实核，
\(X>0,\ Y=PX>0,\ B=\operatorname{diag}(Y/X)\)。
以下可取有限表，或紧有限格上连续严格正的核和严格正连续函数。
乘子的上下界可以随格改变。
\[
 BP\ \text{无需对易},\qquad BX=PX,\qquad B-P\succeq0 .
\]
最后一式的证明是
\[
 \langle f,(B-P)f\rangle
  ={1\over2}\int P(x,y) X(x)X(y)
             \left|{f(x)\over X(x)}-{f(y)\over X(y)}\right|^2dx\,dy .
\]
因此对 \(s>0\)
\[
 \langle X,[(P+s)^{-1}-(B+s)^{-1}]X\rangle\ge0 .
\]
常数、一次项和二次项的 \(X\) 矩均相等。代入
\[
 x\log x=\int_0^\infty
             [x/(1+s)-1+s/(x+s)]\,ds,\qquad 0\log0=0 ,
\]
得
\[
          \langle X,P\log P\,X\rangle
               \ge\int X Y\log(Y/X).                               \tag{60}
\]
可先在有界正积分区间比较，再用谱定理取极限。
用 \(x^p\) 的标准积分也有
\[
 \langle X,P^p X\rangle-\langle X,B^p X\rangle
 \begin{cases}
 \le0,&0<p<1,\\
 \ge0,&1<p<2,\\
 \le0,&2<p<3 .
 \end{cases}                                                       \tag{61}
\]
确实，写 \(p=n+\alpha,\ 0<\alpha<1\)，用正权
\((\sin\pi\alpha/\pi)s^{\alpha-1}\,ds\) 积
\(x^{n+1}/(x+s)\)。除去 \(n\le2\) 次多项式后只余
\((-s)^{n+1}/(x+s)\)。最后一个区间还包括端点 \(p=3\)，
直接用 \(PX=BX\) 和 \(P\le B\)。
本证明未由 \(P\le B\) 直接断言二次及更高幂的算子序。

## 1　同一圆，两个时长

取 \(0<t<R,\ b=t/2\)，时间均为可用格长，\(P=K_{R-t}\)，
\(X=K_b(\cdot,z),Y=K_{R-b}(\cdot,z)\)，给 (60)–(61) 积掉 \(z\)。
用 \(q(x,z)=K_b(x,z)^2/Z_R(t)\)，
\(p(x,z)=K_b(x,z)K_{R-b}(x,z)/Z_R(R)\)。
同一空间热谱仍为 \(\nu_v\)。令概率对的 Rényi 散度为
\(D_\alpha(p\Vert q)=\log\int p^\alpha q^{1-\alpha}/(\alpha-1)\)，
一次取 KL 极限。于是
\[
 \boxed{
 \begin{aligned}
    D_\alpha(p\Vert q)&\le D_\alpha(\nu_R\Vert\nu_t),&&0<\alpha\le2,\\
    D_2(p\Vert q)&=D_2(\nu_R\Vert\nu_t)
                   =S_R(2R-t)+S_R(t)-2S_R(R),\\
    D_\alpha(p\Vert q)&\ge D_\alpha(\nu_R\Vert\nu_t),&&2\le\alpha\le3 .
 \end{aligned}}                                                    \tag{62}
\]
各阶比较都在**同一个**有限格上。
一次的差正是 \(\widetilde g_b\)，所以 \(\widetilde g_b\ge0\)。
二次可达等号，超过二次的一般方向相反。
这比用时间 Taylor 估计得到的端点符号更直接。

设有限格的 \(K_b\) 连续严格正。除 \(K_{R-t}\) 在某一列的
\(X\) 上仅有一个有效本征值外，(60) 对该列严格。
因为若有等号，则每个 \(s>0\) 的预解式差在 \(X\) 上都为零，
于是 \((B-P)(B+s)^{-1}X=0\)，第一条二次型使
\((B+s)^{-1}X\) 是 \(X\) 的倍数。\(B\) 在该列只能是常数。
这项严格性没有假设或给出统一余量。

## 2　对同一热圆的原读法

[TANGENT (58)](TANGENT.md) 仅用 \(0\le\widetilde g_b\le D_+(2b)\)。
所以上述引理可直接取代 (57) 的微分包络与下降性，
(58) 中的 \(o_R(1)\) 可删。上端由
\(D_+(2b)-\widetilde g_b=D(p\Vert q)\ge0\)。
只得到切线两端符号，不从这里推断 \(\widetilde g_b\) 对 \(b\) 的逐步单调。

在 \(0<\alpha<2\) 的区间，不应对两个散度的大小自行取等。
还可以用 resolvent 的非负差证别的标量向量不等式，
但这里没有给出将整张谱按同一随机通道送到两端联合律的构造。
