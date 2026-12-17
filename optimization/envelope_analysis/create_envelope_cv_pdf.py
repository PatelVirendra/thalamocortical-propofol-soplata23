#!/usr/bin/env python
"""
Generate PDF Report for Envelope CV Band Comparison (8-20 Hz vs 8-12 Hz)
Output: optimization/compare_alpha_beta_envelope_cv_report.pdf
"""

import os
import sys
from reportlab.lib.pagesizes import letter
from reportlab.lib import colors
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, Image, KeepTogether, HRFlowable
)
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle


def generate_pdf():
    pdf_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "compare_alpha_beta_envelope_cv_report.pdf"))
    img_path = os.path.abspath(os.path.join(os.path.dirname(__file__), "compare_alpha_beta_envelope_cv.png"))

    doc = SimpleDocTemplate(
        pdf_path,
        pagesize=letter,
        rightMargin=40,
        leftMargin=40,
        topMargin=40,
        bottomMargin=40
    )

    styles = getSampleStyleSheet()

    # Custom styles
    title_style = ParagraphStyle(
        'DocTitle',
        parent=styles['Heading1'],
        fontName='Helvetica-Bold',
        fontSize=18,
        leading=22,
        textColor=colors.HexColor('#1a237e'),
        spaceAfter=6
    )

    subtitle_style = ParagraphStyle(
        'DocSubtitle',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=10,
        leading=14,
        textColor=colors.HexColor('#424242'),
        spaceAfter=12
    )

    h2_style = ParagraphStyle(
        'Heading2Custom',
        parent=styles['Heading2'],
        fontName='Helvetica-Bold',
        fontSize=13,
        leading=16,
        textColor=colors.HexColor('#283593'),
        spaceBefore=12,
        spaceAfter=6
    )

    body_style = ParagraphStyle(
        'BodyCustom',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=9.5,
        leading=13.5,
        textColor=colors.HexColor('#212121'),
        spaceAfter=8
    )

    callout_style = ParagraphStyle(
        'CalloutText',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=10,
        leading=14,
        textColor=colors.HexColor('#004d40'),
    )

    table_header_style = ParagraphStyle(
        'TableHeader',
        parent=styles['Normal'],
        fontName='Helvetica-Bold',
        fontSize=9,
        leading=11,
        textColor=colors.white,
        alignment=1
    )

    table_cell_style = ParagraphStyle(
        'TableCell',
        parent=styles['Normal'],
        fontName='Helvetica',
        fontSize=8.5,
        leading=11,
        alignment=1
    )

    story = []

    # Title
    story.append(Paragraph("Envelope Coefficient of Variation (CV) Band Comparison", title_style))
    story.append(Paragraph("Diagnostic Analysis for C-State Variability Floor Band Selection | NEURON Dataset", subtitle_style))
    story.append(HRFlowable(width="100%", thickness=1.5, color=colors.HexColor('#1a237e'), spaceAfter=10))

    # Metadata Section
    meta_text = """
    <b>Data Source:</b> NEURON propofol 30s dataset (<code>sim_data_propofol_20260714_073830.pkl</code>)<br/>
    <b>Evaluation Window:</b> Fixed C-State Window (20.0s to 23.0s, 3.0s duration)<br/>
    <b>Filtering:</b> Order 2 Butterworth zero-phase SOS bandpass filters (8-20 Hz vs. 8-12 Hz)<br/>
    <b>Metric:</b> Envelope Coefficient of Variation (CV = &sigma; / (&mu; + &epsilon;)) on Hilbert analytic magnitude
    """
    story.append(Paragraph(meta_text, body_style))
    story.append(Spacer(1, 8))

    # Table Section
    story.append(Paragraph("1. Primary Summary Comparison Table (Native fs = 10,000 Hz)", h2_style))
    
    data_table_native = [
        [
            Paragraph("Trimming Buffer", table_header_style),
            Paragraph("Core Window (s)", table_header_style),
            Paragraph("8-20 Hz Envelope CV", table_header_style),
            Paragraph("8-12 Hz Envelope CV", table_header_style),
            Paragraph("Percentage Diff (%)", table_header_style)
        ],
        [Paragraph("200 ms / side", table_cell_style), Paragraph("20.2 - 22.8s", table_cell_style), Paragraph("0.232130", table_cell_style), Paragraph("0.395320", table_cell_style), Paragraph("<b>+70.30%</b>", table_cell_style)],
        [Paragraph("<b>300 ms / side</b>", table_cell_style), Paragraph("20.3 - 22.7s", table_cell_style), Paragraph("<b>0.233316</b>", table_cell_style), Paragraph("<b>0.391225</b>", table_cell_style), Paragraph("<b>+67.68%</b>", table_cell_style)],
        [Paragraph("400 ms / side", table_cell_style), Paragraph("20.4 - 22.6s", table_cell_style), Paragraph("0.235707", table_cell_style), Paragraph("0.403421", table_cell_style), Paragraph("<b>+71.15%</b>", table_cell_style)],
        [Paragraph("500 ms / side", table_cell_style), Paragraph("20.5 - 22.5s", table_cell_style), Paragraph("0.241716", table_cell_style), Paragraph("0.408495", table_cell_style), Paragraph("<b>+69.00%</b>", table_cell_style)],
    ]

    t_native = Table(data_table_native, colWidths=[100, 95, 110, 110, 105])
    t_native.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#1a237e')),
        ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('GRID', (0, 0), (-1, -1), 0.5, colors.HexColor('#bdbdbd')),
        ('BACKGROUND', (0, 2), (-1, 2), colors.HexColor('#e8eaf6')), # highlight 300ms
        ('TOPPADDING', (0, 0), (-1, -1), 5),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 5),
    ]))
    story.append(t_native)
    story.append(Spacer(1, 10))

    # Downsampled Table
    story.append(Paragraph("2. Robustness Check Table (Downsampled fs = 200 Hz)", h2_style))
    data_table_ds = [
        [
            Paragraph("Trimming Buffer", table_header_style),
            Paragraph("8-20 Hz Envelope CV", table_header_style),
            Paragraph("8-12 Hz Envelope CV", table_header_style),
            Paragraph("Percentage Diff (%)", table_header_style)
        ],
        [Paragraph("200 ms / side", table_cell_style), Paragraph("0.278879", table_cell_style), Paragraph("0.418388", table_cell_style), Paragraph("<b>+50.02%</b>", table_cell_style)],
        [Paragraph("300 ms / side", table_cell_style), Paragraph("0.252731", table_cell_style), Paragraph("0.420819", table_cell_style), Paragraph("<b>+66.51%</b>", table_cell_style)],
        [Paragraph("400 ms / side", table_cell_style), Paragraph("400 ms / side", table_cell_style), Paragraph("0.393495", table_cell_style), Paragraph("<b>+61.40%</b>", table_cell_style)],
        [Paragraph("500 ms / side", table_cell_style), Paragraph("0.244359", table_cell_style), Paragraph("0.398085", table_cell_style), Paragraph("<b>+62.91%</b>", table_cell_style)],
    ]
    t_ds = Table(data_table_ds, colWidths=[120, 130, 130, 140])
    t_ds.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, 0), colors.HexColor('#283593')),
        ('ALIGN', (0, 0), (-1, -1), 'CENTER'),
        ('VALIGN', (0, 0), (-1, -1), 'MIDDLE'),
        ('GRID', (0, 0), (-1, -1), 0.5, colors.HexColor('#bdbdbd')),
        ('TOPPADDING', (0, 0), (-1, -1), 4),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 4),
    ]))
    story.append(t_ds)
    story.append(Spacer(1, 10))

    # Figure Image
    if os.path.exists(img_path):
        story.append(Paragraph("3. Visual Diagnostic Figure", h2_style))
        story.append(Image(img_path, width=520, height=470))
        story.append(Spacer(1, 10))

    # Conclusion & Recommendation Callout Box
    story.append(Paragraph("4. Plain Language Conclusion & Recommendation", h2_style))

    conclusion_html = """
    <b>1. Higher Modulation Sensitivity:</b> Across all trimming buffers, the <b>8-12 Hz (Narrow Alpha)</b> band shows a <b>~65% to 70% HIGHER envelope CV</b> (~0.391) compared to the <b>8-20 Hz</b> band (~0.233).<br/><br/>
    <b>2. Mechanistic Explanation:</b> The 8-12 Hz band directly isolates T-current driven thalamocortical alpha bursts. The wider 8-20 Hz band incorporates uncoupled low-beta background noise (13-20 Hz) that raises the mean envelope (&mu;), artificially dampening envelope variability (&sigma; / &mu;) by ~40%.<br/><br/>
    <b>3. Recommendation:</b> The C-state variability floor term MUST use the <b>8-12 Hz narrow alpha band</b> to accurately penalize unmodulated alpha rhythms without noise dampening.
    """

    callout_table = Table([[Paragraph(conclusion_html, callout_style)]], colWidths=[520])
    callout_table.setStyle(TableStyle([
        ('BACKGROUND', (0, 0), (-1, -1), colors.HexColor('#e0f2f1')),
        ('BOX', (0, 0), (-1, -1), 1.5, colors.HexColor('#004d40')),
        ('TOPPADDING', (0, 0), (-1, -1), 8),
        ('BOTTOMPADDING', (0, 0), (-1, -1), 8),
        ('LEFTPADDING', (0, 0), (-1, -1), 10),
        ('RIGHTPADDING', (0, 0), (-1, -1), 10),
    ]))
    story.append(callout_table)

    doc.build(story)
    print(f"Generated PDF report at: {pdf_path}")


if __name__ == '__main__':
    generate_pdf()
