import time
import feedparser
import json
import os
import requests

TICKER = "QNCX"
RSS_URL = f"https://feeds.finance.yahoo.com/rss/2.0/headline?s={TICKER}&region=US&lang=en-US"
SEEN_ARTICLES_FILE = "seen_articles.json"
CHECK_INTERVAL_SECONDS = 300  # Check every 5 minutes

# Telegram Configuration
TELEGRAM_BOT_TOKEN = os.environ.get("TELEGRAM_BOT_TOKEN")
TELEGRAM_CHAT_ID = os.environ.get("TELEGRAM_CHAT_ID")

def send_telegram_message(message):
    """Sends a message to a Telegram chat."""
    if not TELEGRAM_BOT_TOKEN or not TELEGRAM_CHAT_ID:
        print("Telegram configuration missing. Please set TELEGRAM_BOT_TOKEN and TELEGRAM_CHAT_ID environment variables.")
        return

    url = f"https://api.telegram.org/bot{TELEGRAM_BOT_TOKEN}/sendMessage"
    payload = {
        "chat_id": TELEGRAM_CHAT_ID,
        "text": message,
        "parse_mode": "HTML"
    }
    try:
        response = requests.post(url, json=payload)
        response.raise_for_status()
        print("Successfully sent Telegram alert.")
    except requests.exceptions.RequestException as e:
        print(f"Error sending Telegram message: {e}")

def load_seen_articles():
    """Loads the set of previously seen article URLs."""
    if os.path.exists(SEEN_ARTICLES_FILE):
        try:
            with open(SEEN_ARTICLES_FILE, "r") as f:
                return set(json.load(f))
        except json.JSONDecodeError:
            return set()
    return set()

def save_seen_articles(seen_articles):
    """Saves the set of seen article URLs to a file."""
    with open(SEEN_ARTICLES_FILE, "w") as f:
        json.dump(list(seen_articles), f)

def check_for_news():
    """Checks the RSS feed for new articles and alerts if found."""
    print(f"Checking for news for {TICKER} at {time.strftime('%Y-%m-%d %H:%M:%S')}...")
    feed = feedparser.parse(RSS_URL)

    seen_articles = load_seen_articles()
    new_articles_found = False

    # Process entries backwards to send the oldest new ones first
    for entry in reversed(feed.entries):
        link = entry.link
        if link not in seen_articles:
            # We found a new article!
            title = entry.title
            published = entry.get('published', 'No publish date')

            # Print prominent alert to the console
            print("\n" + "="*50)
            print("🚨 NEW ARTICLE ALERT! 🚨")
            print(f"Ticker: {TICKER}")
            print(f"Title: {title}")
            print(f"Published: {published}")
            print(f"Link: {link}")
            print("="*50 + "\n")

            # Send Telegram alert
            message = (
                f"🚨 <b>NEW ARTICLE ALERT: {TICKER}</b> 🚨\n\n"
                f"<b>Title:</b> {title}\n"
                f"<b>Published:</b> {published}\n"
                f"<b>Link:</b> {link}"
            )
            send_telegram_message(message)

            seen_articles.add(link)
            new_articles_found = True

    if new_articles_found:
        save_seen_articles(seen_articles)
    else:
        print("No new articles found.")

def main():
    if not TELEGRAM_BOT_TOKEN or not TELEGRAM_CHAT_ID:
        print("WARNING: Telegram bot token or chat ID not set. You will not receive Telegram alerts.")
        print("Please set TELEGRAM_BOT_TOKEN and TELEGRAM_CHAT_ID environment variables.")

    print(f"Starting Stock Alerter for {TICKER}. Press Ctrl+C to stop.")

    # Run once immediately on start
    try:
        while True:
            check_for_news()
            print(f"Sleeping for {CHECK_INTERVAL_SECONDS} seconds...")
            time.sleep(CHECK_INTERVAL_SECONDS)
    except KeyboardInterrupt:
        print("\nStopping Stock Alerter. Goodbye!")

if __name__ == "__main__":
    main()
