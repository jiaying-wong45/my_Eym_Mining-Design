import unittest

from PIL import Image, ImageDraw

from enzyme_miner.reaction_ocr import arrow_from_pixels, reaction_lines


class ReactionImageTests(unittest.TestCase):
    def test_restores_direction_from_arrowhead_shape(self):
        image = Image.new("L", (60, 40), 255)
        draw = ImageDraw.Draw(image)
        draw.line([(10, 20), (49, 20)], fill=0, width=2)
        draw.line([(41, 12), (49, 20), (41, 28)], fill=0, width=2)
        box = (9, 11, 42, 19)
        self.assertEqual(arrow_from_pixels(image, box), "→")
        self.assertEqual(arrow_from_pixels(image.transpose(Image.Transpose.FLIP_LEFT_RIGHT), box), "←")

    def test_plain_horizontal_stroke_is_not_a_direction(self):
        image = Image.new("L", (60, 40), 255)
        ImageDraw.Draw(image).line([(10, 20), (49, 20)], fill=0, width=3)
        self.assertIsNone(arrow_from_pixels(image, (9, 11, 42, 19)))
        self.assertEqual(reaction_lines(["一 瓶 甘 油"]), [])

    def test_reaction_text_retains_direction_and_chemical_charges(self):
        self.assertEqual(reaction_lines(["甘 油 → 甘 油 酸"]), ["甘油 → 甘油酸"])
        self.assertEqual(reaction_lines(["A + NAD+ < = > B + NADH"]), ["A + NAD+ <=> B + NADH"])
        self.assertEqual(reaction_lines(["CTP ← 胞 苷"]), ["CTP ← 胞苷"])
