import unittest

import numpy as np

from main_general import AnalizzatoreFormaOnda, FormaOnda


class TestEfficienzaCarica(unittest.TestCase):
    def test_efficienza_rispetta_polarita_e_soglia(self):
        for polarita, attesi in (
            ("negative", [1, 0, 0, 0, 0, 0, 0]),
            ("positive", [0, 0, 0, 0, 0, 0, 1]),
        ):
            config = {
                "intervalli_temporali": {
                    "canale_1": {"t0": 0, "tinf": 1, "tsup": 2, "dT": 1}
                },
                "soglie_efficienza": {
                    "canale_1": {"soglia_V": 1, "soglia_Q": 1}
                },
                "impedenza": {"canale_1": 1},
                "polarita": {"canale_1": polarita},
            }
            analizzatore = AnalizzatoreFormaOnda(config)
            for carica, atteso in zip((-2, -1, -0.5, 0, 0.5, 1, 2), attesi):
                with self.subTest(polarita=polarita, carica=carica):
                    onda = FormaOnda(
                        np.array([0., 1., 2.]),
                        np.array([0., 0., 2 * carica]),
                        1,
                        0,
                    )
                    parametri = analizzatore.calcola_parametri(onda)
                    self.assertEqual(parametri["q_sig"], carica)
                    self.assertEqual(parametri["eff_Q"], atteso)


if __name__ == "__main__":
    unittest.main()
