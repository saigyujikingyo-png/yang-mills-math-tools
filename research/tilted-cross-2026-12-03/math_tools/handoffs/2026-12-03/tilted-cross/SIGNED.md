# 重新利用同一组端点的符号与时间自伴性

原表、热项和工作风险见[原设计](../tilted-spectrum/GAIN-PLAN.md)。这里用原来给交叉项取绝对值之前的左右两端。两个盒子、同一六方向直和及各个法向实 Fourier 频率都沿用原定义。令 \(d=(1-U_y^2)/2,\ u=p_{yz}\) 为半迹，
\[
 p=du,\quad g=d[\beta(1-u^2)-3u]/4,\quad q=g+5p/4 .
\]
时间真空一步记为 \(P\)，旧投影 \(\Pi\) 投到整条 x 线上的 \(p,Pp\)。同一源残差为 \(R=(1-\Pi)Pq\)。下文所有内积在同一真空里取。频率对称保证实数表示。站点读数用重数 \(1,2,\ldots,2,1\) 除以 L 求平均。

## 1　消去一项交叉自由度

用[上轮冻结表](../tilted-spectrum/gain-fit.json)所定义的
\[
 B=(P-\rho)p,\quad z=g+sp+tPp,\qquad w=Pg+\alpha p+\lambda Pp .
\]
定义真值
\[
 a=\|p\|^2,\quad r=\|B\|^2,\quad c=(p,B),\quad
 (d_0,e)=((p,z),(B,z)),\quad (f,l)=((p,w),(B,w)),
 \qquad (U,V,H)=(\|z\|^2,\|w\|^2,(z,w)).
\]
记下划线为下端，上划线为上端，交叉的上划线代表绝对上端。消去第一列得
\[
 r'=r-c^2/a,\quad e'=e-cd_0/a,\quad l'=l-cf/a,\quad
 W=(\Pi z,\Pi w)=d_0 f/a+e'l'/r'.
\]
于是 \((R,z)=(R,q)=H-W\)。原有七个模式均满足 \(t<0,\rho\ge0\)。再令
\[
 F=\alpha-\rho(s-\lambda+t\rho)<0,\qquad J=s-\lambda+2t\rho .
\]
由 \((Pp,g)=(p,Pg)\) 精确得到
\[
 e-tr=-Fa+Jc-\rho d_0+f,\qquad
 e'-tr'\ge Z:=-F\underline a-|J|\bar c-\rho\bar d_0-\bar f-
 \bar c(\bar d_0-t\bar c)/\underline a .                         \tag{1}
\]
这在逐链对称编译后也成立，脚本核对至 \(5\cdot10^{-16}\)。

置 \(r_*=\underline r-\bar c^2/\underline a>0\)。
把 e 的原始区间 \([e_{\rm lo},e_{\rm hi}]\) 变成
\(E_+=e_{\rm hi}+\bar c\bar d_0/\underline a,\ E_-=-e_{\rm lo}+\bar c\bar d_0/\underline a\)。
同理将 l 与 f 变成 \(L_\pm\)。这些区间都跨零。若 \(e'=-x<0\)，(1) 给 \((-t)r'\ge Z+x\)。故
\[
 K_-=\min\{ E_-/r_*,\,(-t)E_-/(Z+E_-)\}
\]
上控 \(x/r'\)，第二项只在 \(Z>0\) 时用。交叉只须上端，异号乘积无需付费。因而
\[
 W\le\Lambda:=\min\{\Lambda_{\rm old},\
 \bar d_0\bar f/\underline a+
 \max(E_+L_+/r_*,K_-L_-)\},\qquad
 \|\Pi z\|^2\le X_*:=\bar d_0^2/\underline a+
 \max(E_+^2/r_*,K_-E_-).                                      \tag{2}
\]
\(\Lambda_{\rm old}\) 是[原绝对逆矩阵费用](../tilted-spectrum/GAIN.md)舍入前的数。数据见 [signed.json](signed.json)，每个原内积按 \(10^{-14}\) 计。最弱 \(4^3,\pi\) 的 e、l 原有符号端点外放两单位后分别为 \([-836227979,443375325]\)、\([-15293721,19466916]\)。\(\underline H=68943048\)，取整费用从 48779433 降至 26564268。故交叉下端从 20163615 提至 42378780。

## 2　同一个交叉也压低旧残差的分母

在真实最佳旧预测上加 \(bz,\ b\ge0\)。改善为 \(2b(H-W)-b^2U\)。
记 \(m=\underline H-\Lambda>0\)。当 \(2bm-b^2\bar U>0\)，先除以 \(\bar V\) 即有下端。再用
\(\|R\|^2=V-\|\Pi w\|^2\le\bar V-W^2/X_*\)。若
\[
 \eta=\frac{2bm-b^2\bar U}{\bar V-\Lambda^2/X_*}>0,\qquad
 \bar V>\Lambda^2/X_*,\qquad bX_*\ge\eta\Lambda,                 \tag{3}
\]
则改善至少为 \(\eta\|R\|^2\)。事实上将分母移到左边，需验的二次式在 \(W\le\Lambda\) 的最小值取在 \(\Lambda\)。对原点也可直接对频率正交直和用 Cauchy，分别平均 \(\Lambda,X_*\) 再用 (3)。若加 \(bq\)，保留相同的 W、\(X_*\)，只把 \(\bar U\) 改成[实际单片费用](MIRROR.md)的上端。

|范围|增加的词|共同 b|原工作下端|重算后的工作下端|
|---|---|---:|---:|---:|
|两盒全部七模|z|14867/100000000|0.0183326006%|0.0863882681%|
|去掉两个 π|z|60787/100000000|1.3101975403%|1.3133540501%|
|原点，整线校正|z|26399/50000000|0.9150893526%|1.0166397916%|
|原点，仅加一个 q|q|40039/100000000|0.0075315902%|0.7709639475%|

表内下端向下取整，选 b 和取较好项只用已同时覆盖的端点。这些行都从**总体最佳旧预测**出发。连旧预测也冻结时须另扣 \(\|\Pi w\|^2\)，本轮没有证明这笔钱足够。z 含 \(Pp\)，给定另一面墙后不可当作局部原始词。下一篇专门消去这项。
