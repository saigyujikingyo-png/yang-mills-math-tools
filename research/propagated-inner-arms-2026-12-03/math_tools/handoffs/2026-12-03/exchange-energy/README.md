# Wilson 盒内交换与局部墙预测

[证明与条件](../../../../scalar/shear_exchange_energy.md) · [标准库复算](../../../../scalar/shear_exchange_energy.py) · [有理结果](shear_exchange_energy.json)

## 可直接使用的量

* 对原各向同性作用，时间列和曲边界空间盒都可按两份路径逐片换序。原真空中任意切片态可用式 (1)、(2)、(8)。端点费用为 \(8\beta m\)，其中一半来自桥的归一化。单列的逐格衰减可取 0.0045，适用充分大的 \(\beta\) 和正文所列空间周期。
* 对有界分离词，式 (10) 只需左词实际接触的盒数，条件协方差免端点费。把两个条件均值分别换成有限墙段预测时仍按式 (1) 付费。选 \(n=\lceil a^{-\epsilon}\rceil\)、\(R\le(\epsilon\log(1/a)/400000)^{1/5}\)，物理缓冲趋零，误差比任意指定的正幂小。
* 剩余任务是保留墙的相关。研究下一步时对固定物理 \(h=4da\) 与同一归一源，比较不同平移墙的预测，或在同一晚阶 \(z\) 上证明式 (8) 的 \(4d B_{\mathcal W}(P^dz)/(n\|z\|^2)\) 保有正份额。控制盒内记忆并不保证这一份额。

## 反向核查

1. 秩三周期墙有慢记忆。这里对真实路径计费，允许存在这类指定墙。固定 \(\beta=2.299188\) 的确认链没有用于推断渐近起效点。
2. 两条独立链中一条为墙、一条完全刷新，可有零内部记忆而墙特征值任意接近一。复算给墙特征值 \(999999/1000000\)，第 24 步仍有 \(0.999976\) 以上相关。
3. 数据只认 7b62ed15 的 8e742267 确认档。定向矩形 \(J\) 有一维交替分量，\(r_1\) 按一般中心化态计费。[工具侧原件](https://github.com/saigyujikingyo-png/yang-mills-math-tools/blob/62ad18a20da6da0beee6c55789f1b67ba8bbbcda/research/joint-omission-2026-12-03/math_tools/handoffs/2026-12-03/joint-field/PURITY_BRIDGE.md)的交替投影及纯度对照均已逐字节复出。二至四步真实三向交叉配对、物理态的四阶矩仍缺。两批见证的工作区间都含零，不将其正端解释为真实条件方差上端。

## 离线复算

从包根运行下列命令，均只读。首项只需 Python 标准库，后两项另需 NumPy。对应 JSON 分别放在本目录及同级 joint-field 目录。第一项核验 27 个有序端点比、256 对自由端轨迹、非对易曲墙例、六种取向的开盒行列式、常数和慢墙反例。一般证明由正文给出。

~~~sh
python3 -B -m scalar.shear_exchange_energy
python3 -B -m scalar.shear_cyclic_gain
python3 -B -m scalar.shear_bridge_purity controls
~~~

12 月 3 日复用项目 48 小时外部源扫描，数学物理及格点源无新改动。对照 [Aizenman–Peled](https://arxiv.org/abs/1808.08351) 的随机场边界影响问题，独立高斯外场的前提在这里不具备。这里实际检验的是有符号、非齐次的开放交换链。未采用外来质量间隙假设。
