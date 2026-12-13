# 同一对普通热圆，第四列保号与第三根约束

## 1　结论及依赖

使用[第 85 轮实形状表](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md)和其到支撑相的传递假设。四轴来自同一裸作用、同一减法、同一极限提取。记立方空间边长 \(T\)，普通热迹包括各扇区全部重数，读 \(s,2s\) 两个周期，\(P=Z(2s)/Z(s)^2,\ m=T/s\)。下列每行只要求 \(P\ge p,\ m\ge M\)，都推出

\[
                         T\Delta_\xi>0.00331.                         \tag{H1}
\]

| 纯度下端 \(p\) | 所需长宽比 \(M\) | 分流点 \(x_0\) | 第三根上端 \(b\) | 第 85 轮 WIDE 的 \(M\) |
|---:|---:|---:|---:|---:|
| .50 | 50 | .8647 | .00492 | 150 |
| .49 | 70 | .9000 | .02600 | 300 |
| .45 | 120 | .9300 | .12000 | 500 |
| .40 | 200 | .9600 | .29000 | 1000 |
| .375 | 270 | .9700 | .40200 | 1450 |
| .35 | 470 | .9800 | .59500 | 3600 |
| .34 | 770 | .9890 | .73000 | |
| .335 | 1600 | .9940 | .86000 | |
| .3334 | 8192 | .9980 | .97100 | |

还有两种替代输入。

* 对每个 \(1/3<p\le1/2\)，\(P\ge p,\ m>160+66/\sqrt{p-1/3}\) 也足够。此式简便，表中各行更省。
* 在 \(s=T/2\) 另读 \(3s\)，若
  \(\delta=(1-3P+2Z(3s)/Z(s)^3)/6\le2^{-800}\)，同样有 (H1)。两首项的比例任意。

与 [WIDE](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/WIDE.md) 及 [TWO](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/TWO.md) 共用换轴恒等式和消元多项式。此处改为只压第三根，单独收第五列，对第四列只用三项乘积和的符号，并用形状凸性控制近简并的头两根。各行是充分条件，未作全局最优声明。没有测得生产格同一提取上的输入。若只接受热迹假设而不接受逐相传递，下文停在原谱及横向递推的输入。

## 2　五列中只要求四列小

以下令 \(T=1,\ \tau=7/8\)。令 \(p_{\rm sh}\) 为四维热力学压强已减去后的形状函数。固定另两轴长 1，记
\[
 g(x)=x[p_{\rm sh}(\infty,x,1,1)-p_{\rm sh}(\infty,\infty,1,1)],
 \quad\lambda_i(x)=g(x)-E_i(x,1,1),\quad
 a_i(n)=e^{\tau[\lambda_i(n\tau)-n g(\tau)]}.
\]
每列非增、取值在 \([0,1]\)，缺项补零，\(a_1(1)=1\)。以下 \(p_j\) 表示未归一幂和，\(e_j\) 表示初等对称和。共同配分给
\[
                p_j(a(n))=p_n(a(j))\quad(1\le j,n\le5).             \tag{H2}
\]
[ANGLE (1)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/ANGLE.md) 给 \(g\) 凸且非增。[COOL (8)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/COOL.md) 给 \(xg(x)\) 非增。前者特别给出
\[
                   a_1(3)\ge a_1(2)^2.                             \tag{H3}
\]
设
\[
 \eta=2^{-110},\quad \zeta=2^{-50},\qquad
 e_3(a(n))\le\eta\ (n=1,2,3),\quad e_3(a(5))\le\zeta.               \tag{H4}
\]
第四列允许任意非负尾。写 \(v=a_2(1), d=1-a_1(2)\)。本节至第 4 节证明
\[
        d<2^{-19}\quad(v\le1/4),\qquad
        d<2^{-38}\quad(v\ge1/4).                                   \tag{H5}
\]

## 3　保留 Newton 差的符号

置 \(R_j=1+v^j,\ w=e_2(a(2))-v^2\)，形式幂和 \(P_0=2,P_1=x,P_j=xP_{j-1}-yP_{j-2}\)。令
\[
 s_j=(R_j^2-P_j(R_2,v^2+w))/2,\quad
 D_j=P_j(R_3,s_3)-P_3(R_j,s_j).
\]
[TWO (D78)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/TWO.md) 的恒等式和同一次展开给
\[
\begin{split}
 s_3&=v^3+\tfrac32(1+v^2)w,\\
 D_4&=\tfrac32 w[(1+6v^2+v^4)w-4v^3(1-v)^2],\\
 D_5-\tfrac54(1+v)(1+v^2)D_4
      &=\tfrac{15}8(1+v)(1+v^2)^2(1-v)^2w^2.                       \tag{H6}
\end{split}
\]
这些多项式对 \(v,w\) 的次数分别至多 \(15,5\)，复算用 \(16\times6\) 个有理格点作恒等验证。由 (H2)，对 \(2\le j\le5\) 有
\[
 0\le p_1(a(j))-R_j=\sum_{i>2}a_i(1)^j
          \le v\sum_{i>2}a_i(1)\le e_3(a(1))\le\eta.
\]
故上述列 \(e_1\le2.01,\ e_2\le e_1^2/2\)。对第 2、3 列，\(p_j-P_j(e_1,e_2)\) 在 \(j=3,4,5\) 的绝对值依次至多 \((3,11,27)\eta\)。这是将
\(3e_3,4e_1e_3-4e_4,5(e_1^2-e_2)e_3-5e_1e_4+5e_5\) 与
\(e_{r+1}\le e_1 e_r/(r+1)\) 合用。

在 \(|x|\le2.01,|y|\le2.1\) 上，三个 \(P_j\) 对 \(x\) 的导数绝对值上端取 \(19,67,232\)，对 \(y\) 取 \(7,25,84\)。若 \(x,y\ge0\)，前者可取 \(13,34,130\)，将正项和负项各自取绝对上端后用最大者即可。用 \(p_2(a(j))=p_j(a(2))\) 先得
\[
             |s_j-e_2(a(j))|\le (11,25,81)_j\,\eta .
\]
于是各条连线均在导数所用矩形内。再用 \(p_j(a(3))=p_3(a(j))\) 得
\[
        |D_4-3e_3(a(4))|\le550\eta,\qquad
        |D_5-3e_3(a(5))|\le1772\eta.
\]
例如第一上端由 \(11+67+25\cdot11+19+7\cdot25\) 给出。第四列的 \(3e_3\) 带正号，故
\[
 D_4\ge-550\eta,\qquad
 (1-v)^2w^2\le\tfrac8{15}[3\zeta+(1772+5\cdot550)\eta]<2^{-49}.       \tag{H7}
\]
将两项先各自取绝对值会失去第四列的节省。

## 4　凸性排除近等高分支

记 \(h=1-v,\ A=1-v^2,\ C=1-v^3,\ f=1-a_1(3),\ \sigma=\sqrt{6\eta}\)。对总质量 \(s\ge1\) 的非增列，三次独立抽样依次避开已抽标签，给
\(6e_3/s^3\ge(\sum_{i>2}a_i/s)^2\)，故第 2、3 列的尾和至多 \(\sigma\)。比较首两根并保留首根乘全部余根，得
\[
       2d\le A+\sigma,\quad w\ge d(A-d),\quad
       2f\le C+\sigma,\quad f\le2d-d^2.                            \tag{H8}
\]
最后一项来自 (H3)。

**第一段。** 若 \(v\le1/4\)，则 \(A-d>2/5,\ h\ge3/4\)，(H7) 给 \(d<2^{-19}\)。

**中段。** 若 \(1/4\le v\le31/32\)，反设 \(d\ge d_*=2^{-38}\)。则 \(w\ge d/64,\ w<2^{-18}\)，而
\[
             w_*=\frac{4v^3h^2}{1+6v^2+v^4}\ge2^{-17}.
\]
由 (H6) 得 \(D_4\le-\tfrac32 w\,2^{-18}<-550\eta\)，矛盾。

**近等高段。** 若 \(v>31/32\)，再设 \(d\ge d_*\)。由 (H8)，\(d\le1.01h\)，尤其 \(h>0\)。此处 \(A\ge1.96h,\ 2.9h\le C\le3h\)，两列首项均大于一半。对 \(j=2,3\)，写 \(d_2=d,d_3=f\)。由首根乘余根的精确式、第一根乘余根二阶和至多 \(\eta\)，得
\[
   0\le e_2(a(j))-v^j-d_j(1-v^j-d_j)\le3\eta.
\]
结合 \(s_3\) 的误差，得到
\[
          2.9w\le\tfrac32(1+v^2)w\le f(C-f)+100\eta.                \tag{H9}
\]
若 \(2d\ge C/2\)，则 \(d/h\in[29/40,1.01]\)。在此区间用凹函数两端值得 \(d(A-d)\ge.89h^2\)。左侧至少 \(2.9\cdot.89 h^2\)，右侧至多 \(2.25h^2+100\eta\)，矛盾。于是 \(f\le2d<C/2\)，可在右侧以 \(2d\) 代 \(f\)。保留中间系数后整理得
\[
          (5-3v^2)d^2\le h^2(1+2v+3v^2)d+200\eta .
\]
因 \(100\eta<d_*^2/4\)，有 \(d\le4h^2\)，继而
\(w\le8h^3+3\eta\le.26h^2,\ w_*\ge.45h^2\)。由 \(1+6v^2+v^4\ge7\)，
\[
           D_4\le-wh^2\le-.95dh^3\le-d^{5/2}/10<-550\eta.
\]
这就证明 (H5)。近等高时未用固定的谱分离下端。

## 5　从第四列的符号到 (H1)

记 \(b_0=p_{\rm sh}(\infty,1,1,1)\)。由 \(g(2\tau)\le g(\tau)/2\)，
\[
 \tfrac32\tau g(\tau)\le-\log(1-d)\le100d/99 .
\]
用 [X4](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/RECTANGLES.md) 的横轴放大法。每次将待放开的一条轴先由 1 缩到 \(\tau\)，其余已放开的轴按 X4 换回 1。三次差相加，令 \(l=(1-\tau^2)^{-1}\)，有
\[
       g(\tau)\le200d/(297\tau)\le d,\qquad
       b_0\le(1+l+l^2)g(\tau)/\tau\le21d.                        \tag{H10}
\]
以下 \(S_{\mathbf L}\) 是以真空能归一后的对数热迹。用 [FIVE (64)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/FIVE.md)，在 \(\mathbf L\in[1,X]^3\) 有
\(S_{\mathbf L}(1)\le S_{1^3}(1)+X^3 b_0\)，因未除真空的对数沿每轴的导数上端为其余三轴长度之积乘 \(b_0\)。

* 若 \(v\le1/4\)，由 \(a_1(1)=1\) 及尾和界，
  \(S_{\tau,1,1}(\tau)\le\log(1.251)\)。以 X1 交换时间和第一根空间轴，
  \(S_{1^3}(1)\le S_{1^3}(\tau)= S_{\tau,1,1}(1)+g(\tau)-\tau g(1)\)。
  取 \(X=21/4\)，有
  \(S_{X^3}(1)\le\log(1.251)+(1+21X^3)2^{-19}<\log(1.26)\)。
  在 \(X/(7/4)=3\) 的非首项热权至多 \(.26^3<1/55<e^{-4}\)。
  由 [PAIR §5](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-thermal85/PAIR.md) 得 \(\Delta_\xi\ge.0175/X=1/300\)。
* 若 \(v\ge1/4\)，再要求 \(e^{S_{1^3}(1)}\le129/64\)，下两节均将验证。由
  \(21\cdot832^3\cdot 2^{-38}<7/136\le\log[(17/8)/(129/64)]\)，在整段
  \([1,832]^3\) 有 \(e^{S_{\mathbf L}(1)}\le17/8\)。任意三不同指标热权乘积至多
  \((17/24)^3\)。冷却到 104，归一谱第三对称和至多
  \((17/24)^{309}(17/8)^3/6\)，因每项取出 103 次幂，剩余项求和。
  [MOMENTS §3](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/MOMENTS.md) 的有符号消元取 \(k=2,h'=3,D=9\)，
  [SMALL](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/SMALL.md) 与 [RANK (75)–(76)](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/293033bbaf38fc5a87d4a7575f974b8a9fc1cf54/research/physical-cooling85-2026-12-12/math_tools/handoffs/2026-12-12/physical-cooling85/RANK.md) 所需数值为
\[
 B=\max(2^9 4^3,3\cdot4^5),\qquad C'_2=8^3[B\binom{54}9]^3,\qquad
              2C'_2\,17^{312}<6\cdot24^{309}8^3.
\]
  所以第一步 \(C'_2\mathcal M(104)<1/2\)，加倍递推及 (74) 给
  \(\Delta_\xi\ge\log 2/208\)。这里 \(\mathcal M\) 使用**整个**横向倍率区间 \([1,8]^3\)。

上述实形状表的固定长度比较先在同一提取上完成。对逐相结论，使用 RANK 的第一层表靠近第二层表及其微小松弛，再在每个原盒固定时距细化，随后放大原盒。未把极限表内的非整数时距视为单一有限格上的可测时刻，也未选取对所有体积共同的格距。若只知一张抽象阵列而无原相传递，不作 (H1) 的相结论。

## 6　只读一次纯度

记 \(r=1/m,\ u_i=e^{-r E_i(1,1,1)},\ x=u_2\)。则 \(u_1=1,\ \sum u_i\le1/p\le3\)。若 \(x\le x_0\)，各行均有
\[
                 \sum_{i>1}u_i^{4m/7}
       \le (1/p-1)x_0^{4M/7-1}<1/55.
\]
用 PAIR §5 于原立方即可。否则 \(x>x_0\)。若 \(u_3\ge b\)，从已排序的谱删去所有更小项只会增大纯度，第三项再减到 \(b\) 也只增大纯度。事实上，附加项 \(y\) 对纯度的导数与 \(y\sum u_i-\sum u_i^2\) 同号，此处和取其前项。于是
\[
                 p\le\frac{1+x^2+b^2}{(1+x+b)^2}.
\]
右边在 \([x_0,1]\) 上只须取两端最大值，表中每行均给矛盾。因此 \(u_3<b\)。**这里完全允许第三项以后的总和大于 \(b\)。**

由 X4，\(g(r)\le\log(1/p)/(1-r^2)\le4/3\)。用 ANGLE (2) 于 \(r,n\tau,1\)，记
\(c_n=\min((n\tau-r)/(1-r),(1-r)/(n\tau-r))\)。因 \(g(1)\le g(r)\)，
\[
   a_i(n)\le e^{(4/3)\tau}u_i^{\tau m c_n}\le(7/2)u_i^{\tau m c_n}.
\]
对 \(j=3,5\) 及 \(n\le j\)，
\(\tau m c_n\ge\tau(m-1)/(j\tau-1/m)\)，后者随 \(m\ge50\) 增。取在 \(M\) 点的下整 \(l_j\)，逐行检验
\(b^{l_3-1}\le2^{-115},\, b^{l_5-1}\le2^{-55}\)。
每列前两项各至多 1，其余总和至多 \(7b^{l_j-1}\)，所以 \(e_1\le3\)，
\(e_3\le(9/2)\cdot7 b^{l_j-1}\le32 b^{l_j-1}\)，得到 (H4)。也有
\(e^{S_{1^3}(1)}\le2+2b^{m-1}\le129/64\)。

对通式 \(m>160+66/\sqrt{p-1/3}\)，直接取 \(b=1-240/m\)（此时 \(m>320\)）。若 \(u_3\ge b\)，则 \(x\in[b,1]\)。上面的比值在 \(x=b\) 比 \(x=1\) 大，所以
\[
          p\le\tfrac13+\frac{2(1-b)^2}{3(1+2b)^2}
                  =\tfrac13+\frac{12800}{3(m-160)^2},
\]
矛盾。直接用实幂，\(\tau m c_n-1\ge(m-1-j)/j\)，且
\(-\log b\ge(240/m)(1+120/m)\)。两式相乘在 \(j=3,5\) 分别至少为 \(80,48\)，严格大于 \(115\log 2,55\log 2\)。余下同上。

## 7　时长比为二的三个读数

改取 \(r=1/2\)，\(K=129/64\)。以 \(u_i/\sum u_i\) 为概率列，第三对称和为 \(\delta\)。同样的三抽样不等式给二项后的概率至多 \(\sqrt{6\delta}\)，故
\(\sum u_i\le2/(1-\sqrt{6\delta})\le K\)。
于是 \(e^{S_{1^3}(1)}\le K,\ g(1/2)\le(4/3)\log K<1,\ e_3(u)\le K^3\delta\le2^{-796}\)。由 ANGLE，
\[
      a_i(1)\le e^{1/4} u_i^{2\tau(2\tau-1)},\qquad
                2\tau(2\tau-1)>1 .
\]
故 \(e_3(a(1))\le e^{3/4}K^3\delta<\eta\)。

对 \(2\le n\le5\)，X2 给
\(\sum_i e^{\lambda_i(n\tau)/2}\le e^{1/2}K^{2n\tau-1}\)。每一互异三项的乘积在时长 \(\tau-1/2\) 上可用 \(\lambda_i(n\tau)\le1-E_i(1)/(2n\tau-1)\)，其中 \(E_i(1)=E_i(1,1,1)\)。得到
\[
     e_3(a(n))\le \frac{(2K^{\,j})^3}{6}\,4\,
             (2^{-796})^{(2\tau-1)/(2n\tau-1)} .
\]
在 \(n=2,3\) 用 \(j=5\)、指数下端 \(3/17\)，在 \(n=5\) 用 \(j=8\)、指数下端 \(3/31\)，有理乘方即得 (H4)。

## 8　检查与边界

运行 **python3 -B twoheight.py**。包含消元恒等式、扰动偏导上界、三段矛盾、换轴费用、加倍递推起点、九行两分支与三个读数的乘幂比较。所有小数在程序中为有理数。程序不验证实形状表的存在、原相传递或未测得的普通纯度。给定普通圆 \(s\) 的统计值，须同时提供两圆联合误差并核对同一空间与裸参数。保持 \(s\) 放大空间会改变谱，表格没有提供这一步的外推。
