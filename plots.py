import json
from pathlib import Path
from xml.etree import ElementTree as ET


COLORS = ("firebrick", "royalblue", "seagreen")


def element(parent, tag, **attrs):
    return ET.SubElement(parent, tag, {key.replace("_", "-"): str(value) for key, value in attrs.items()})


def label(parent, x, y, value, anchor="middle", **attrs):
    text = element(parent, "text", x=x, y=y, text_anchor=anchor, **attrs)
    text.text = str(value)


def scale_label(number):
    return f"{number:g}".replace(".", ",")


def plot(path, x_label, y_label, x_ticks, y_ticks, series):
    svg = ET.Element("svg", xmlns="http://www.w3.org/2000/svg", viewBox="0 0 760 470")
    element(svg, "rect", width=760, height=470, fill="white")
    group = element(svg, "g", font_family="Arial, sans-serif", font_size=16)
    left, top, width, height = 88, 75, 622, 320
    floor = top + height

    def x_position(x):
        return left + width * x / x_ticks[-1]

    def y_position(y):
        return floor - height * y / y_ticks[-1]

    for y_tick in y_ticks:
        y = y_position(y_tick)
        element(group, "line", x1=left, y1=y, x2=left + width, y2=y, stroke="lightgray")
        label(group, left - 12, y + 5, scale_label(y_tick), "end")
    for x_tick in x_ticks:
        label(group, x_position(x_tick), floor + 24, scale_label(x_tick))
    element(group, "path", d=f"M {left} {top} V {floor} H {left + width}", stroke="black", fill="none")
    label(group, left, 30, y_label, "start", font_size=20)
    label(group, left + width / 2, floor + 56, x_label)

    for index, (name, color, points) in enumerate(series):
        pairs = [(x_position(x), y_position(y)) for x, y in points]
        element(group, "polyline", points=" ".join(f"{x:.3f},{y:.3f}" for x, y in pairs),
                stroke=color, stroke_width=2.5, fill="none")
        if name:
            x = left + index * 142
            element(group, "line", x1=x, y1=53, x2=x + 25, y2=53, stroke=color, stroke_width=2.5)
            label(group, x + 34, 58, name, "start")

    ET.ElementTree(svg).write(path, encoding="utf-8", xml_declaration=True)


def main():
    output = Path("results")
    data = json.loads((output / "a3_results.json").read_text(encoding="utf-8"))
    curves = [
        (f"{scale_label(float(duration))} с", color, case["records"])
        for color, (duration, case) in zip(COLORS, data["curves"].items())
    ]
    plot(output / "temperature.svg", "Доля времени сжатия", "Температура, К",
         [0, 0.25, 0.5, 0.75, 1], range(0, 501, 100),
         [(name, color, [(point["x"], point["T"]) for point in records])
          for name, color, records in curves])
    plot(output / "pressure.svg", "Объём, л", "Давление, кПа",
         range(4), range(0, 401, 100),
         [(name, color, [(point["V_l"], point["p_kPa"]) for point in records])
          for name, color, records in curves])

    checks = data["checks"]
    sweep = sorted([*data["sweep"], checks["root_case"]], key=lambda case: case["tau"])
    plots = (
        ("final_temperature", "Температура в конце, К", "Tf", range(0, 501, 100), COLORS[0], sweep),
        ("work", "Работа сжатия, Дж", "work_input", range(0, 401, 100), COLORS[1], sweep),
        ("entropy", "Производство энтропии, Дж/К", "entropy_prod", [0, 0.025, 0.05, 0.075, 0.1],
         COLORS[0], data["sweep"]),
    )
    for filename, title, field, ticks, color, cases in plots:
        plot(output / f"{filename}.svg", "Время сжатия, с", title,
             range(0, 101, 25), ticks,
             [(None, color, [(case["tau"], case[field]) for case in cases])])


if __name__ == "__main__":
    main()
