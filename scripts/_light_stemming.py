LONG_WORD_STEM_MIN_LENGTH = 7


def light_stem_token(token, *, no_stem_tokens=()):
    token = (token or "").strip()
    if not token:
        return ""
    if token.isdigit() or token in set(no_stem_tokens or ()):
        return token

    if token.endswith("ies") and len(token) > 4:
        token = token[:-3] + "y"
    elif token.endswith("es") and len(token) > 4:
        token = token[:-2]
    elif token.endswith("s") and len(token) > 3 and not token.endswith("ss"):
        token = token[:-1]

    if len(token) < LONG_WORD_STEM_MIN_LENGTH:
        return token

    if token.endswith("ivity") and len(token) > 7:
        return token[:-5] + "iv"
    if token.endswith("ingly") and len(token) > 8:
        return token[:-5]
    if token.endswith("edly") and len(token) > 7:
        return token[:-4] if token[:-4] else token
    if token.endswith("ing") and len(token) > 7:
        return token[:-3]
    if token.endswith("ed") and len(token) > 6:
        if token[:-1].endswith("e"):
            return token[:-1]
        return token[:-2]
    if token.endswith("tion") and len(token) > 7:
        return token[:-3]
    if token.endswith("sion") and len(token) > 7:
        return token[:-3]
    if token.endswith("ity") and len(token) > 7:
        return token[:-3]
    if token.endswith("ive") and len(token) > 7:
        return token[:-1]
    return token
