# 基本 SU(2) 的单边电得分有两个锐常数

沿用 [BOUNDED (1)–(3)](BOUNDED.md)。基本四元数球取半径一。记当前有向空间边为 \(x\in S^3\)，从改动电面、另一电面、四个磁面得到的同向单位钉为 \(a,b,v_1,\ldots,v_4\)。\(\chi=(v_1+\cdots+v_4)/4\)。设
\[
 \lambda=\beta/s,\quad h=\beta b+4s\beta\chi,\quad
 d=\lambda a+h,\quad r=|d|,\quad A(r)=I_2(r)/I_1(r),\quad
 y=A(r)d/r.
\]
零场取 \(y=0\)。由球面的一维积分，\(y=E[x\mid\hbox{其余所有边}]\)。于是
\[
 \Psi=\frac{\lambda^2}{\beta}(A(\lambda)-a\cdot y),
      \qquad\Lambda_e=\Psi-\beta(1-\chi\cdot y).
\]
对 \(\beta\ge1,\ 0<s\le1\) 和所有外部有
\[
                  \boxed{-2\le\Psi\le(9+\sqrt{17})\beta.}          \tag{11}
\]
上下端分别在允许 \(\beta\to\infty\) 时达到常数极限。该命题针对 (2) 的正规化电项，不声称整臂求和会同时达到两端。

## 1　径向导数

在外场 \(r>0\) 下，\(Y=1-\cos\theta\) 相对 Lebesgue 的密度正比于 \(Y^{1/2}(2-Y)^{1/2}e^{-rY}\)，\(0<Y<2\)。在这个密度前乘 \(Y\) 后分部积分，
\[
 r E Y=3/2-E\frac{Y}{2(2-Y)},\qquad
 0\le r A'(r)=r\operatorname{Var}Y=EY-\operatorname{Cov}
                       \left(Y,\frac{Y}{2(2-Y)}\right)\le EY.
\]
协方差非负可直接取两份独立 \(Y\) 作差。故 \(0\le A'(r)\le 3/(2r^2)\)。另 \(r EY\to 3/2,\ r^2 A'(r)\to3/2\)，由变量 \(rY\) 的零、一、二阶矩与形状 \(3/2\) 的 Gamma 密度作支配收敛即可。

因 \(a\cdot y\le A(\lambda+|h|)\)，有
\[
 -\Psi\le\tfrac32\,\frac{1+4s}{1+s+4s^2}\le2 .
\]
末式等价于 \((4s-1)^2\ge0\)。取 \(s=1/4\) 及全部钉同向，\(\beta\to\infty\) 时达到 \(-2\)。

## 2　反向钉

设 \(s_*=(\sqrt{17}-1)/8\)，即 \(s_*(1+4s_*)=1\)。

* \(s\ge s_*\) 时，直接用球面直径，\(\Psi/\beta\le 2/s_*^2=9+\sqrt{17}\)。
* \(7/25\le s\le s_*\) 时 \(|h|\le\lambda\)，所以 \(a\cdot y\ge0\)，\(\Psi/\beta\le625/49<13\)。
* \(0<s\le7/25\) 时，令 \(p=s(1+4s)\)，有 \(r\ge(1-p)\lambda>0\)。\(d\) 与 \(a\) 夹角的正弦至多 \(p\)，余弦非负，所以 \(1-a\cdot d/r\le p^2\)。径向项用上节的导数界，得到
\[
  \frac{\Psi}{\beta}\le(1+4s)^2+
       \frac{3(1+4s)}{2\beta(1-p)}
       \le \frac{3911347}{317500}<13 .
\]

取 \(s=s_*+\beta^{-1/2}\)，令 \(b,v_1,\ldots,v_4\) 全与 \(a\) 反向。此时 \(r=\beta(1+4s-1/s)\to\infty\) 且 \(a\cdot d/r=-1\)，给 \(\Psi/\beta\to9+\sqrt{17}\)。这些是实际格上可逼近的外场。先取单位场，再把五个非指定面的各自对边设为 \(-I\)。周期至少四时五根对边互异，不碰指定面的钉。每一有限格邻域的 Haar 正性保留，未声称这些构型典型。

两端兼容 [BOUNDED (9)](BOUNDED.md)。\(s\downarrow0\) 固定 \(\beta\) 时 \(u=a\cdot b\)，
\[
          \Psi(0)=\tfrac12\beta(1-u^2)-\tfrac32 u .                \tag{12}
\]
注意取 \(\beta\to\infty\) 与取 \(s\to0\) 是两次不同的操作。

## 3　原场核对

在 [原 16 份公开场](https://github.com/saigyujikingyo-png/yang-mills-math-tools/tree/2b672016df9d3f885dc0aa5091b8de0029455426/research/two-cut-gap-2026-12-12/scalar/mixed_paired_cover_probe_data) 上只取 \(s=t=1\)，普通四维、\(\beta=2.299188\)、\(12^3\times6\)。格上没有改动耦合。对每个锚点 \(k\) 取两真端 \(k,k+3\)，第一臂的改动时间边从 \(k+i\) 到 \(k+i+1\)，镜像从 \(k-i\) 到 \(k-i-1\)，分别列 \(i=0,1\)。不重用当前片的条件平均来冒充对面预测。

[fields.py](fields.py) 检查了 995328 个定向局部项及逐片的四分摊磁价。每行除以 \(m=5184\)，使用原得分、(6) 二次式、只积电项、两项都积四个读法。各臂内的原聚合样本离均方根依次为 \(0.01648970,0.05728747,0.01426011,0.01116398\)。二次读法保证小 \(s\) 的条件矩有界，在本例 \(s=1\) 时它的噪声反而较大。

[FIELDS.txt](FIELDS.txt) 保留四种读法的全部 \(4\times4\) 交叉。减均值乘积时使用不同原链，误差为八链逐链删一所得一标准误。两项都积的镜像协方差按 \(i=0,1\) 分别为 \((-16.00\pm12.53)\times10^{-6}\) 与 \((1.68\pm13.83)\times10^{-6}\)。原读法 \(i=0\) 还出现 \((-74.93\pm26.76)\times10^{-6}\)。真实对角应非负。这里保留负读数用于检查旧样本的分辨力和平衡敏感性，未作截零、合并或上端认证。两个放置不要求同值。旧档没有 \(s,t\) 各自变化时的真实条件律，不能从该对角端点外推 (10) 的积分。
