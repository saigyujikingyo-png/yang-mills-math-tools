# 次指数中的时间系数和退化形状

本页只讨论 \(SU(2)\) 基本表示的几何时间 [JOIN (1284)](JOIN.md)。记
\(n=L_i,\ M=V/n,\ a=L_j/n,\ b=L_k/n\)，交换横轴使 \(0<a\le b\)。写
\(\mathcal U(\theta)=n\Phi_i(\theta)\)。由 \(\theta=2\pi s\) 换元，
\[
       T_i=\frac{\sqrt M}{4}
            \int_0^{2\pi}\frac{d\theta}{\sqrt{\mathcal U(\theta)}} .
                                                                    \tag{1291}
\]
和主作用的角积分相比，这里更依赖小角区域。下面先给伸长扭转轴及固定形状的展开，再处理横向周期趋于无穷导致的过渡。

## 1　共同格距修正和伸长扭转轴

用 [LIMIT (1259)–(1260)](../small-shape76/LIMIT.md) 的 \(F=F_{a,b},\ G=G_{a,b}\) 两函数，置
\[
 K(a,b)=\int_0^{2\pi}\frac{d\theta}{\sqrt F},\qquad
 J(a,b)=\frac12\int_0^{2\pi}\frac{G}{F^{3/2}}\,d\theta .
\]
由 \(F\ge F_1=\theta(2\pi-\theta)/(2\pi)\) 和 \(G/F\le C\)，二者有限且严格正。对任意横向比有
\[
 T_i=\frac{\sqrt M}{4}
       \left(K(a,b)-n^{-2}J(a,b)+O(n^{-4}K(a,b))\right).
                                                                    \tag{1292}
\]
这直接由 (1260) 的一致相对余项和倒平方根的 Taylor 得到。在 \(0<a\le b\le1\) 时，非零横向标号的 \(F,G\) 贡献为
\(O(\sin^2(\theta/2)e^{-c/b})\)，由 [EXTREME (1267)](../small-shape76/EXTREME.md) 的同一指数和。用一维积分算出
\[
 T_i=\frac{\pi\sqrt{2\pi M}}4
   \left(1-\frac{\pi^2}{96 n^2}+O(n^{-4}+e^{-c/b})\right).
                                                                    \tag{1293}
\]
具体地 \(G_1/F_1=\theta(2\pi-\theta)/24\)，而在权
\([\theta(2\pi-\theta)]^{-1/2}\) 下 \(\theta(2\pi-\theta)\) 的平均为 \(\pi^2/2\)。负号与 [ACTION (1288)](ACTION.md) 的严格上端一致。

## 2　横向展开时要保留的角函数

令
\[
 c_n=\frac{n^3}{4}\int_{[-\pi,\pi]^3}
    \frac1{\sinh^2\!\left(\frac n2\omega(\sum_{\nu=1}^3\ell(p_\nu))\right)}
                               \,\frac{d^3p}{(2\pi)^3},
 \qquad \ell(t)=2-2\cos t .
\]
有 \(c_n\asymp1\)，且
\[
               c_n=\frac16+\frac{2\pi^2}{45 n^2}+O(n^{-4}).
                                                                    \tag{1294}
\]
变量换为 \(y_\nu=np_\nu\) 后，\(r_n(y)=n\omega(\sum_\nu\ell(y_\nu/n))\) 在基本域与 \(|y|\) 可比。故 \(c_n\) 的被积函数在零点只如 \(|y|^{-2}\)，远处有一致指数衰减。其值是三方向连续格积分
\(\int f_\theta(r_n(y))\,d^3y/(2\pi)^3\) 的小角二次系数。将 [LIMIT (1260)](../small-shape76/LIMIT.md) 的同一证明用于三方向连续积分，余项仍为 \(O(n^{-4}\sin^2(\theta/2))\)，再取 [LIMIT (1265)](../small-shape76/LIMIT.md) 的三维二次系数即得 (1294)。

若 \(b\ge1,\ 0<\theta\le1\)，有两条一致估计
\[
 \boxed{\begin{split}
 \frac{\mathcal U(\theta)}{b\theta^2}
   &=a c_n+\frac{\log(1/\theta)}{2\pi}
        +O\left(\frac1{b\theta}+\log(2+a)+a\theta\right),\\
 \frac{\mathcal U(\theta)}{b\theta^2}
   &\asymp\frac1{b\theta}+1+a+\log(1/\theta).
 \end{split}}                                                       \tag{1295}
\]
这里 \(n\) 允许固定。证明在真实频域 \([-\pi n,\pi n]\) 内完成，全程有 \(r_n\asymp |y|\)。横向频率是步长 \(2\pi/a,2\pi/b\) 的有限周期表，单变量的半轴上被积函数随坐标绝对值递减。即使奇周期，矩形和与积分的差也由网格宽乘零点函数值的常倍控制，因两半轴的端点至多多出一格。

先把 \(b\) 方向的和换为 \(b\) 倍归一积分。对其余固定的横坐标 \(x\)，零截面上的时间积分至多
\(C\theta^2 e^{-c|x|}/(\theta+|x|)\)。当 \(|x|\ge\theta\) 时直接用
\(f_\theta(r_n)\le C\theta^2 e^{-c|y|}/|y|^2\) 及
\(\int (t^2+x^2)^{-1}dt=\pi/|x|\)，当 \(|x|<\theta\) 时按 \(x=0\) 的单轴零模上端 \(C\theta\)。对剩余 \(x\) 的格标求和，这一步的总误差至多
\(C(\theta+a\theta^2\log(2+a))\)。

现在剩余二维积分写为
\[
 G_n(x)=\int_{[-\pi n,\pi n]^2}
              f_\theta(r_n(t,v,x))\,\frac{dt\,dv}{(2\pi)^2}.
\]
它随 \(|x|\) 递减，且
\(G_n(x)\le C\theta^2 e^{-c|x|}(1+\log_+(1/|x|))\) 对 \(x\ne0\) 成立，按二维极坐标直接积分上式即可。只把 \(x\ne0\) 的和换成 \(a\) 倍积分，差至多首个网格宽内的 \(G_n\) 积分乘 \(C a\)，即 \(O(\theta^2\log(2+a))\)。若网格端点不对称，另一端的误差由同一界控制。这一运算保留了 \(x=0\) 的整项。

三维积分本身为 \(c_n\theta^2+O(\theta^3)\)。确实对
\(v=\sin^2(\theta/2)/\sinh^2(r_n/2)\)，有
\(0\le v-\log(1+v)\le\min(v,v^2/2)\)，在 \(|y|=\theta\) 内外分开积分即得。另一方面
\[
 G_n(0)=\frac{\theta^2}{2\pi}\log(1/\theta)+O(\theta^2).
\]
在 \(|(t,v)|\le1\) 以 \(\log(1+\theta^2/(t^2+v^2))\) 替换原函数，误差在积分中为 \(O(\theta^2)\)，由 \(r_n=r+O(r^3/n^2)\) 及正弦、双曲正弦的小量式得到。外域直接用指数衰减。圆盘内再以二维极坐标积分即为所示对数。合并三步、用 \(a\le b\)，得 (1295) 第一式。

为得第二式，下端先用 [SHAPE (1225)](../small-shape76/SHAPE.md) 及零横标的线性项，得
\(\mathcal U/(b\theta^2)\ge c(1+a+1/(b\theta))\)。第一式中的全部余项据此受左侧本身的常倍控制，因而
\(\log(1/\theta)\le C\mathcal U/(b\theta^2)\)。上端由第一式直接给出。

## 3　统一过渡律

在 \(b\to\infty,\ 0<a\le b\) 时，令 \(D=\log(b(1+a))\)。则
\[
 \boxed{\qquad
    T_i=\sqrt{\frac M b}\,
       \frac{D}{\sqrt{a c_n+D/(2\pi)}+\sqrt{a c_n}}\,
                      (1+O((\log b)^{-1/2})).
 \qquad}                                                           \tag{1296}
\]
该相对误差对 \(n\ge4\) 一致。因此还有所有有限形状的两侧比较
\[
   T_i\asymp
     \sqrt{\frac{M}{1+b}}\,
       \frac{1+\log(1+b)}
                   {\sqrt{1+a+\log(1+b)}} .
                                                                    \tag{1297}
\]

证明置 \(\theta=e^{-t}\)，
\(Y(t)=\mathcal U(e^{-t})/(b e^{-2t})\)。
由 (1295)，
\[
 Y(t)\asymp e^t/b+1+a+t,\qquad
 |Y(t)-(a c_n+t/(2\pi))|
          \le C(e^t/b+\log(2+a)+a e^{-t}).
\]
故 \(\sqrt b\int_0^1\mathcal U^{-1/2}d\theta=\int_0^\infty Y^{-1/2}dt\)。在 \(t>D\) 的尾巴直接用 \(e^t/b\)，总量至多 \(C/\sqrt{1+a}\)。原角在 \([1,\pi]\) 的相同归一积分亦有此界。对 \(0\le t\le D\)，先把 \(Y\) 换成 \(1+a c_n+t/(2\pi)\)，再去掉 1。第一步的绝对误差至多
\[
 C\int_0^D\frac{e^t/b+\log(2+a)+a e^{-t}}
                        {(1+a+t)^{3/2}}\,dt
 \ \le\ \frac{C'}{\sqrt{1+a}}
       \left[1+\log(2+a)\min\left(1,\frac{D}{1+a}\right)\right] .
\]
其中 \(e^t/b\) 的积分为 \(O(1+a)\)，分母只用 \(1+a\) 即足。第二步用平方根原函数直接相减，代价 \(O(1/\sqrt{1+a})\)。剩下主积分为
\[
  \int_0^D\frac{dt}{\sqrt{a c_n+t/(2\pi)}}
       =\frac{2D}{\sqrt{a c_n+D/(2\pi)}+\sqrt{a c_n}}.
\]
当 \(a\le D\) 时绝对误差有界，主积分至少 \(c\sqrt D\)。当 \(a>D\) 时相对误差至多 \(C(D^{-1}+\log(2+a)/a)\)。两者均给 (1296) 的精度。对另一半角积分用反射，再乘 (1291) 的系数即得。若 \(b\) 留在有界区间，则用 \(F_1\le\mathcal U\le C\)（[SHAPE (1225)](../small-shape76/SHAPE.md)） 得 \(T_i\asymp\sqrt M\)，从而 (1297) 对全部形状成立。

特别地，\(a/\log b\to0\) 时 \(T_i\sim\sqrt{2\pi M\log b/b}\)。若 \(a/\log b\to\infty\)，则 \(T_i\sim n\log(ab)/(2\sqrt{c_n})\)。中间比例由 (1296) 给出。在两条横向周期同阶而显著长于 \(n\) 时，时间多出一个全对数。若只长一条横向周期，则出现的是平方根对数。直接用三维连续角势计算 (1291) 会在零角给发散积分，所需截断来自原频率表。

## 4　轴的次序确能反转

与主作用严格按长度反向排序不同，在两类依次增大的环面上有
\[
 \begin{split}
 (L_1,L_2,L_3)=(2m,3m,3m)
     &\quad\Longrightarrow\quad T_1>T_2=T_3,\\
 (L_1,L_2,L_3)=(m,m^2,m^2)
     &\quad\Longrightarrow\quad T_1<T_2=T_3
 \end{split}
 \qquad (m\text{ 充分大}).
                                                                    \tag{1298}
\]
第二例由 (1297) 给出，分别是 \(m\log m\) 和 \(m^{3/2}\) 量级。

对第一例，只须证 \(F_{3/2,3/2}\le c_*F_1\)，其中 \(c_*<3/2\)。
此时由 (1292) 及第二轴的 \(\mathcal U\ge F_1\)，
\(\liminf T_1/T_2\ge\sqrt{3/(2c_*)}>1\)。
令横向非零频率半径 \(r=4\pi\sqrt{j^2+k^2}/3\)，\(u=\sqrt{t^2+r^2}\)。有
\[
 f_\theta(u)\le\frac{4e^{-u}\sin^2(\theta/2)}{(1-e^{-r})^2},
 \qquad u\ge(3|t|+4r)/5,\qquad
 \sin^2(\theta/2)\le2 F_1(\theta)/\pi .
\]
最后一步为 \(\sin(|\pi-\theta|/2)\ge|\pi-\theta|/\pi\) 的平方形式。时间积分后，按 \(\max(|j|,|k|)=l\) 的 \(8l\) 个格点估计。用
\(e^{-4\pi/3}<1/60,\ e^{-16\pi/15}<1/28\)，得可取
\[
 c_*=1+\frac{320}{3\pi^2}
                   \left(\frac{60}{59}\right)^2\frac{28}{27^2}
         <\frac32 .
\]
两条指数界可用 \(\pi>3.14\) 和正指数的十阶 Taylor 部分和逐个验证。两例均可让 \(m\) 比任意 \(h\) 的负幂增长慢，故不能靠形状给时间修正单独套用主作用的排序规则。
