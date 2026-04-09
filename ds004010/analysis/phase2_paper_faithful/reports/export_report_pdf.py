from __future__ import annotations

import html
import re
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import letter
from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
from reportlab.lib.units import inch
from reportlab.platypus import (
    HRFlowable,
    Image,
    KeepTogether,
    PageBreak,
    Paragraph,
    Preformatted,
    SimpleDocTemplate,
    Spacer,
)


ROOT = Path(__file__).resolve().parent
SOURCE = ROOT / "attention_roi_phase_comparison_report.md"
OUTPUT = ROOT / "attention_roi_phase_comparison_report.pdf"


def build_styles():
    styles = getSampleStyleSheet()
    styles.add(
        ParagraphStyle(
            name="BodySmall",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=9.5,
            leading=13,
            spaceAfter=6,
        )
    )
    styles.add(
        ParagraphStyle(
            name="TitleCustom",
            parent=styles["Title"],
            fontName="Helvetica-Bold",
            fontSize=20,
            leading=24,
            alignment=TA_CENTER,
            spaceAfter=14,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Heading1Custom",
            parent=styles["Heading1"],
            fontName="Helvetica-Bold",
            fontSize=16,
            leading=20,
            textColor=colors.HexColor("#1f2937"),
            spaceBefore=8,
            spaceAfter=8,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Heading2Custom",
            parent=styles["Heading2"],
            fontName="Helvetica-Bold",
            fontSize=13,
            leading=17,
            textColor=colors.HexColor("#374151"),
            spaceBefore=6,
            spaceAfter=6,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Heading3Custom",
            parent=styles["Heading3"],
            fontName="Helvetica-Bold",
            fontSize=11,
            leading=14,
            spaceBefore=6,
            spaceAfter=4,
        )
    )
    styles.add(
        ParagraphStyle(
            name="BulletCustom",
            parent=styles["BodyText"],
            fontName="Helvetica",
            fontSize=9.5,
            leading=12.5,
            leftIndent=14,
            firstLineIndent=-8,
            bulletIndent=0,
            spaceAfter=3,
        )
    )
    styles.add(
        ParagraphStyle(
            name="Caption",
            parent=styles["BodyText"],
            fontName="Helvetica-Oblique",
            fontSize=8.5,
            leading=11,
            textColor=colors.HexColor("#4b5563"),
            alignment=TA_CENTER,
            spaceAfter=6,
        )
    )
    styles.add(
        ParagraphStyle(
            name="MonoBlock",
            parent=styles["Code"],
            fontName="Courier",
            fontSize=7.4,
            leading=9,
            spaceAfter=6,
        )
    )
    return styles


def convert_inline(text: str) -> str:
    text = html.escape(text)
    text = re.sub(r"`([^`]+)`", r"<font name='Courier'>\1</font>", text)
    text = re.sub(r"\*\*([^*]+)\*\*", r"<b>\1</b>", text)
    text = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", text)
    text = re.sub(r"\[([^\]]+)\]\(([^)]+)\)", r"<u>\1</u>", text)
    return text


def build_story():
    styles = build_styles()
    story = []
    lines = SOURCE.read_text(encoding="utf-8").splitlines()
    i = 0

    while i < len(lines):
        line = lines[i].rstrip()
        stripped = line.strip()

        if not stripped:
            story.append(Spacer(1, 0.08 * inch))
            i += 1
            continue

        if stripped == "---":
            story.append(Spacer(1, 0.08 * inch))
            story.append(HRFlowable(width="100%", thickness=0.6, color=colors.HexColor("#d1d5db")))
            story.append(Spacer(1, 0.08 * inch))
            i += 1
            continue

        if stripped.startswith("# "):
            story.append(Paragraph(convert_inline(stripped[2:]), styles["TitleCustom"]))
            i += 1
            continue

        if stripped.startswith("## "):
            story.append(Spacer(1, 0.05 * inch))
            story.append(Paragraph(convert_inline(stripped[3:]), styles["Heading1Custom"]))
            i += 1
            continue

        if stripped.startswith("### "):
            story.append(Paragraph(convert_inline(stripped[4:]), styles["Heading2Custom"]))
            i += 1
            continue

        if stripped.startswith("#### "):
            story.append(Paragraph(convert_inline(stripped[5:]), styles["Heading3Custom"]))
            i += 1
            continue

        image_match = re.match(r"!\[([^\]]*)\]\(([^)]+)\)", stripped)
        if image_match:
            caption = image_match.group(1).strip()
            image_path = Path(image_match.group(2).strip())
            if image_path.exists():
                img = Image(str(image_path))
                max_width = 6.7 * inch
                max_height = 8.5 * inch
                scale = min(max_width / img.drawWidth, max_height / img.drawHeight, 1.0)
                img.drawWidth *= scale
                img.drawHeight *= scale
                block = [img]
                if caption:
                    block.append(Spacer(1, 0.05 * inch))
                    block.append(Paragraph(convert_inline(caption), styles["Caption"]))
                story.append(KeepTogether(block))
                story.append(Spacer(1, 0.12 * inch))
            else:
                story.append(Paragraph(f"Missing image: {html.escape(str(image_path))}", styles["BodySmall"]))
            i += 1
            continue

        if stripped.startswith("|"):
            table_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                table_lines.append(lines[i].rstrip())
                i += 1
            story.append(Preformatted("\n".join(table_lines), styles["MonoBlock"]))
            continue

        if stripped.startswith("- "):
            story.append(Paragraph(convert_inline(stripped[2:]), styles["BulletCustom"], bulletText="•"))
            i += 1
            continue

        paragraph_lines = [stripped]
        i += 1
        while i < len(lines):
            nxt = lines[i].strip()
            if not nxt:
                break
            if any(
                nxt.startswith(prefix)
                for prefix in ("# ", "## ", "### ", "#### ", "- ", "|", "![")
            ) or nxt == "---":
                break
            paragraph_lines.append(nxt)
            i += 1
        story.append(Paragraph(convert_inline(" ".join(paragraph_lines)), styles["BodySmall"]))

    return story


def add_page_numbers(canvas, doc):
    canvas.saveState()
    canvas.setFont("Helvetica", 8)
    canvas.setFillColor(colors.HexColor("#6b7280"))
    canvas.drawRightString(doc.pagesize[0] - 0.6 * inch, 0.4 * inch, f"Page {doc.page}")
    canvas.restoreState()


def main():
    doc = SimpleDocTemplate(
        str(OUTPUT),
        pagesize=letter,
        leftMargin=0.65 * inch,
        rightMargin=0.65 * inch,
        topMargin=0.65 * inch,
        bottomMargin=0.55 * inch,
        title="Attention ROI Comparison Report",
        author="OpenAI Codex",
    )
    story = build_story()
    doc.build(story, onFirstPage=add_page_numbers, onLaterPages=add_page_numbers)
    print(OUTPUT)


if __name__ == "__main__":
    main()
